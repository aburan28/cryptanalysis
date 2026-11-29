// Deterministic P-192 line relations on C: v^4 = x^3 + ax + b.
// Standalone diagnostic: GMP supplies field arithmetic; OpenSSL independently
// checks every projected relation in the named P-192 elliptic group.
#include <openssl/bn.h>
#include <openssl/ec.h>
#include <openssl/obj_mac.h>
#include <sys/resource.h>
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmpxx.h>

using Z = mpz_class;
using Sparse = std::map<int, Z>;
struct Point { Z x, v; };
struct Row { std::vector<std::string> keys; };
struct BasisRow { Sparse values, witness; };

static Z p, a, b, order;
static Z mod(Z x) { x %= p; if (x < 0) x += p; return x; }
static Z power(const Z& x, const Z& exponent) {
    Z out;
    mpz_powm(out.get_mpz_t(), x.get_mpz_t(), exponent.get_mpz_t(), p.get_mpz_t());
    return out;
}
static Z inverse(const Z& x) {
    Z out;
    if (mpz_invert(out.get_mpz_t(), x.get_mpz_t(), p.get_mpz_t()) == 0)
        throw std::runtime_error("noninvertible field element");
    return out;
}
static Z rhs(const Z& x) { return mod(x*x*x + a*x + b); }
static bool square_root(const Z& x, Z& root) {
    root = power(mod(x), (p + 1) / 4);
    return mod(root*root) == mod(x);
}
static bool fourth_root(const Z& x, Z& root) {
    Z y;
    if (!square_root(x, y)) return false;
    if (!square_root(y, root) && !square_root(mod(-y), root))
        throw std::runtime_error("square has no fourth-root sign");
    if (mod(root*root*root*root) != mod(x))
        throw std::runtime_error("fourth root replay failed");
    return true;
}
static Z bn_to_z(const BIGNUM* value) {
    char* decimal = BN_bn2dec(value);
    if (!decimal) throw std::runtime_error("BN_bn2dec failed");
    Z result(decimal, 10);
    OPENSSL_free(decimal);
    return result;
}
static std::unique_ptr<BIGNUM, decltype(&BN_free)> z_to_bn(const Z& value) {
    BIGNUM* raw = nullptr;
    std::string decimal = value.get_str();
    if (BN_dec2bn(&raw, decimal.c_str()) == 0)
        throw std::runtime_error("BN_dec2bn failed");
    return {raw, BN_free};
}
static std::vector<Z> divide_root(const std::vector<Z>& coefficients, const Z& root) {
    if (coefficients.size() < 2) throw std::runtime_error("degree underflow");
    std::vector<Z> quotient(coefficients.size() - 1);
    quotient.back() = coefficients.back();
    for (size_t i = quotient.size() - 1; i-- > 0;)
        quotient[i] = mod(coefficients[i + 1] + root*quotient[i + 1]);
    if (mod(coefficients[0] + root*quotient[0]) != 0)
        throw std::runtime_error("seed point misses line polynomial");
    return quotient;
}
static std::vector<Z> line_polynomial(const Z& m, const Z& t) {
    const Z m2 = mod(m*m), t2 = mod(t*t);
    return {mod(b - t2*t2), mod(a - 4*m*t2*t),
            mod(-6*m2*t2), mod(1 - 4*m2*m*t), mod(-m2*m2)};
}
static std::string image_key(const Z& x, const Z& v) {
    return x.get_str() + ":" + mod(v*v).get_str();
}
static bool verify_elliptic_sum(const EC_GROUP* group, BN_CTX* ctx,
                                const std::vector<Point>& section) {
    auto sum = std::unique_ptr<EC_POINT, decltype(&EC_POINT_free)>(
        EC_POINT_new(group), EC_POINT_free);
    auto point = std::unique_ptr<EC_POINT, decltype(&EC_POINT_free)>(
        EC_POINT_new(group), EC_POINT_free);
    if (!sum || !point || EC_POINT_set_to_infinity(group, sum.get()) != 1)
        throw std::runtime_error("OpenSSL point setup failed");
    for (const Point& q : section) {
        if (mod(q.v*q.v*q.v*q.v) != rhs(q.x))
            throw std::runtime_error("quartic point replay failed");
        auto x = z_to_bn(q.x), y = z_to_bn(mod(q.v*q.v));
        if (EC_POINT_set_affine_coordinates(group, point.get(), x.get(), y.get(), ctx) != 1 ||
            EC_POINT_is_on_curve(group, point.get(), ctx) != 1 ||
            EC_POINT_add(group, sum.get(), sum.get(), point.get(), ctx) != 1)
            throw std::runtime_error("OpenSSL elliptic replay failed");
    }
    return EC_POINT_is_at_infinity(group, sum.get()) == 1;
}
static void add_scaled(Sparse& target, const Sparse& source, const Z& scalar) {
    for (const auto& [column, value] : source) {
        Z next = (target[column] + scalar*value) % order;
        if (next < 0) next += order;
        if (next == 0) target.erase(column);
        else target[column] = next;
    }
}
static size_t sparse_rank(const std::vector<Sparse>& rows, size_t& dependencies) {
    std::map<int, BasisRow> basis;
    dependencies = 0;
    for (size_t index = 0; index < rows.size(); ++index) {
        BasisRow current{rows[index], {{static_cast<int>(index), 1}}};
        bool inserted = false;
        while (!current.values.empty()) {
            const int pivot = current.values.begin()->first;
            auto found = basis.find(pivot);
            if (found == basis.end()) {
                const Z scale = [&] {
                    Z out;
                    if (mpz_invert(out.get_mpz_t(), current.values.begin()->second.get_mpz_t(),
                                   order.get_mpz_t()) == 0)
                        throw std::runtime_error("noninvertible pivot");
                    return out;
                }();
                for (auto& [_, value] : current.values) value = (value*scale) % order;
                for (auto& [_, value] : current.witness) value = (value*scale) % order;
                basis.emplace(pivot, std::move(current));
                inserted = true;
                break;
            }
            const Z scale = order - current.values.begin()->second;
            add_scaled(current.values, found->second.values, scale);
            add_scaled(current.witness, found->second.witness, scale);
        }
        if (!inserted && current.values.empty()) {
            Sparse replay;
            for (const auto& [row_index, multiplier] : current.witness)
                add_scaled(replay, rows.at(static_cast<size_t>(row_index)), multiplier);
            if (!replay.empty()) throw std::runtime_error("dependency replay failed");
            ++dependencies;
        }
    }
    return basis.size();
}
int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("usage: p192-bielliptic-line-sweep X_LIMIT PAIR_LIMIT");
        const unsigned long x_limit = std::stoul(argv[1]);
        const unsigned long pair_limit = std::stoul(argv[2]);
        if (x_limit == 0 || x_limit > 100000 || pair_limit == 0 || pair_limit > 100000)
            throw std::runtime_error("limits must be in 1..100000");
        auto started = std::chrono::steady_clock::now();
        auto group = std::unique_ptr<EC_GROUP, decltype(&EC_GROUP_free)>(
            EC_GROUP_new_by_curve_name(NID_X9_62_prime192v1), EC_GROUP_free);
        auto ctx = std::unique_ptr<BN_CTX, decltype(&BN_CTX_free)>(BN_CTX_new(), BN_CTX_free);
        auto prime = std::unique_ptr<BIGNUM, decltype(&BN_free)>(BN_new(), BN_free);
        auto aa = std::unique_ptr<BIGNUM, decltype(&BN_free)>(BN_new(), BN_free);
        auto bb = std::unique_ptr<BIGNUM, decltype(&BN_free)>(BN_new(), BN_free);
        auto rr = std::unique_ptr<BIGNUM, decltype(&BN_free)>(BN_new(), BN_free);
        if (!group || !ctx || !prime || !aa || !bb || !rr ||
            EC_GROUP_get_curve(group.get(), prime.get(), aa.get(), bb.get(), ctx.get()) != 1 ||
            EC_GROUP_get_order(group.get(), rr.get(), ctx.get()) != 1)
            throw std::runtime_error("OpenSSL P-192 parameters unavailable");
        p = bn_to_z(prime.get()); a = bn_to_z(aa.get());
        b = bn_to_z(bb.get()); order = bn_to_z(rr.get());
        if (p % 4 != 3 || a != p - 3 ||
            p != Z("6277101735386680763835789423207666416083908700390324961279") ||
            order != Z("6277101735386680763835789423176059013767194773182842284081"))
            throw std::runtime_error("unexpected P-192 parameters");
        std::vector<Point> lifts;
        unsigned long quartic_x = 0;
        for (unsigned long i = 0; i < x_limit; ++i) {
            const Z x = i;
            Z v;
            if (!fourth_root(rhs(x), v)) continue;
            ++quartic_x;
            lifts.push_back({x, v});
            if (v != 0) lifts.push_back({x, mod(-v)});
        }
        unsigned long trials = 0, split = 0, repeated = 0, nonsplit = 0, duplicate = 0;
        unsigned long duplicate_norm_lines = 0, duplicate_projected_rows = 0;
        std::set<std::string> seen_lines;
        std::set<std::string> seen_norm_lines;
        std::set<std::vector<std::string>> seen_projected_rows;
        std::vector<Row> relations;
        for (size_t gap = 1; gap < lifts.size() && trials < pair_limit; ++gap) {
            for (size_t i = 0; i + gap < lifts.size() && trials < pair_limit; ++i) {
                const Point& left = lifts[i], &right = lifts[i + gap];
                if (left.x == right.x) continue;
                ++trials;
                const Z m = mod((right.v-left.v)*inverse(mod(right.x-left.x)));
                if (m == 0) { ++repeated; continue; }
                const Z t = mod(left.v-m*left.x);
                if (!seen_lines.insert(m.get_str()+":"+t.get_str()).second) {
                    ++duplicate;
                    continue;
                }
                const std::string line_key = m.get_str()+":"+t.get_str();
                const std::string conjugate_key = mod(-m).get_str()+":"+mod(-t).get_str();
                if (!seen_norm_lines.insert(std::min(line_key,conjugate_key)).second)
                    ++duplicate_norm_lines;
                auto residual = divide_root(divide_root(line_polynomial(m,t),left.x),right.x);
                const Z discriminant = mod(residual[1]*residual[1]-4*residual[2]*residual[0]);
                Z square;
                if (!square_root(discriminant,square)) { ++nonsplit; continue; }
                if (discriminant == 0) { ++repeated; continue; }
                const Z denominator = inverse(mod(2*residual[2]));
                const Z x3 = mod((-residual[1]+square)*denominator);
                const Z x4 = mod((-residual[1]-square)*denominator);
                if (x3 == x4 || x3 == left.x || x3 == right.x ||
                    x4 == left.x || x4 == right.x) { ++repeated; continue; }
                const Point third{x3,mod(m*x3+t)}, fourth{x4,mod(m*x4+t)};
                const std::vector<Point> section{left,right,third,fourth};
                if (!verify_elliptic_sum(group.get(),ctx.get(),section))
                    throw std::runtime_error("projected relation is not zero");
                Row row;
                for (const Point& q : section) row.keys.push_back(image_key(q.x,q.v));
                std::sort(row.keys.begin(),row.keys.end());
                if (!seen_projected_rows.insert(row.keys).second)
                    ++duplicate_projected_rows;
                else
                    relations.push_back(std::move(row));
                ++split;
            }
        }
        std::map<std::string,int> columns;
        std::set<std::string> seed_columns;
        for (const Point& point : lifts)
            seed_columns.insert(image_key(point.x, point.v));
        for (const Row& row : relations)
            for (const std::string& key : row.keys)
                if (!columns.count(key))
                    columns.emplace(key, static_cast<int>(columns.size()));
        std::vector<Sparse> rows;
        std::vector<Sparse> fixed_base_rows;
        std::vector<size_t> frequency(columns.size());
        for (const Row& row : relations) {
            Sparse sparse;
            bool fixed_base_closed = true;
            for (const std::string& key : row.keys) {
                int column = columns.at(key);
                sparse[column] += 1;
                ++frequency[column];
                if (!seed_columns.count(key)) fixed_base_closed = false;
            }
            if (fixed_base_closed) fixed_base_rows.push_back(sparse);
            rows.push_back(std::move(sparse));
        }
        size_t private_columns = 0, rows_with_private = 0;
        size_t new_residual_columns = 0, private_residual_columns = 0;
        for (const auto& [key, column] : columns) {
            const bool residual = !seed_columns.count(key);
            if (residual) ++new_residual_columns;
            if (frequency[column] == 1) {
                ++private_columns;
                if (residual) ++private_residual_columns;
            }
        }
        for (const Row& row : relations) {
            bool has_private = false;
            for (const std::string& key : row.keys)
                if (frequency[columns.at(key)] == 1) has_private = true;
            if (has_private) ++rows_with_private;
        }
        size_t dependencies = 0;
        const size_t rank = sparse_rank(rows,dependencies);
        size_t fixed_base_dependencies = 0;
        const size_t fixed_base_rank = sparse_rank(fixed_base_rows,fixed_base_dependencies);
        // One independently known factor-base logarithm can anchor at most
        // one column. This is only a necessary rank gate for a full IC solve.
        const bool fixed_base_rank_gate =
            fixed_base_rank + 1 >= seed_columns.size();
        const auto elapsed = std::chrono::duration<double>(
            std::chrono::steady_clock::now()-started).count();
        rusage usage{};
        if (getrusage(RUSAGE_SELF,&usage) != 0) throw std::runtime_error("getrusage failed");
        std::cout << "{\"curve\":\"prime192v1\",\"x_limit\":" << x_limit
                  << ",\"pair_limit\":" << pair_limit << ",\"quartic_x\":" << quartic_x
                  << ",\"lifted_points\":" << lifts.size() << ",\"pair_trials\":" << trials
                  << ",\"unique_lines\":" << seen_lines.size()
                  << ",\"duplicate_lines\":" << duplicate
                  << ",\"duplicate_norm_lines\":" << duplicate_norm_lines
                  << ",\"split_relations\":" << split << ",\"nonsplit_residuals\":" << nonsplit
                  << ",\"repeated_or_horizontal\":" << repeated
                  << ",\"duplicate_projected_rows\":" << duplicate_projected_rows
                  << ",\"unique_projected_rows\":" << relations.size()
                  << ",\"seed_projected_columns\":" << seed_columns.size()
                  << ",\"projected_columns\":" << columns.size()
                  << ",\"new_residual_columns\":" << new_residual_columns
                  << ",\"private_columns\":" << private_columns
                  << ",\"private_residual_columns\":" << private_residual_columns
                  << ",\"rows_with_private\":" << rows_with_private
                  << ",\"rank\":" << rank << ",\"dependencies\":" << dependencies
                  << ",\"fixed_base_closed_rows\":" << fixed_base_rows.size()
                  << ",\"fixed_base_closed_rank\":" << fixed_base_rank
                  << ",\"fixed_base_dependencies\":" << fixed_base_dependencies
                  << ",\"fixed_base_rank_gate\":"
                  << (fixed_base_rank_gate ? "true" : "false")
                  << ",\"elapsed_seconds\":" << elapsed << ",\"max_rss_kib\":" << usage.ru_maxrss
                  << "}\n";
        if (rank + dependencies != rows.size() ||
            fixed_base_rank + fixed_base_dependencies != fixed_base_rows.size() ||
            split != relations.size() + duplicate_projected_rows ||
            trials != pair_limit)
            throw std::runtime_error("incomplete sweep or rank accounting");
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "p192-bielliptic-line-sweep: " << ex.what() << '\n';
        return 1;
    }
}
