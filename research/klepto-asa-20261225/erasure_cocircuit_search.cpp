// Exhaustive syndrome search for low-weight signature erasures on one fixed matrix.
#include <CommonCrypto/CommonDigest.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
constexpr char ROOT[] = "3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a";
constexpr int N = 150;
constexpr std::size_t TRIPLES = 14885100;
struct Pair { int i, j; };
struct TripleEntry { std::uint64_t syndrome; std::uint32_t meta; };
static_assert(sizeof(TripleEntry) == 16, "triple entry size changed");

std::string sha256(const std::string& input) {
    unsigned char digest[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(input.data(), static_cast<CC_LONG>(input.size()), digest);
    std::ostringstream out;
    for (unsigned char byte : digest) {
        out << std::hex << std::setw(2) << std::setfill('0') << static_cast<int>(byte);
    }
    return out.str();
}

std::uint32_t triple_meta(int i, int j, int k, int a, int b, int c) {
    return (static_cast<std::uint32_t>(i) << 22)
         | (static_cast<std::uint32_t>(j) << 14)
         | (static_cast<std::uint32_t>(k) << 6)
         | (static_cast<std::uint32_t>(a) << 4)
         | (static_cast<std::uint32_t>(b) << 2)
         | static_cast<std::uint32_t>(c);
}

std::array<int, 3> triple_groups(std::uint32_t meta) {
    return {static_cast<int>((meta >> 22) & 255),
            static_cast<int>((meta >> 14) & 255),
            static_cast<int>((meta >> 6) & 255)};
}

void emit(const std::string& digest, std::vector<int> groups, std::size_t pair_count,
          std::size_t triple_count) {
    std::sort(groups.begin(), groups.end());
    groups.erase(std::unique(groups.begin(), groups.end()), groups.end());
    std::cout << "{\"transcript_sha256\":\"" << ROOT << "\",\"syndrome_sha256\":\""
              << digest << "\",\"min_erased\":" << groups.size()
              << ",\"pair_entries\":" << pair_count << ",\"triple_entries\":"
              << triple_count << ",\"witness\":[";
    for (std::size_t i = 0; i < groups.size(); ++i) {
        if (i) std::cout << ',';
        std::cout << groups[i];
    }
    std::cout << "]}\n";
}
}

int main(int argc, char** argv) {
    if (argc != 3 || std::string(argv[1]) != "--input") {
        std::cerr << "usage: search --input SYNDROMES\n";
        return 2;
    }
    std::ifstream file(argv[2], std::ios::binary);
    if (!file) throw std::runtime_error("cannot read syndromes");
    const std::string raw((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    const std::string digest = sha256(raw);
    std::istringstream stream(raw);
    std::string root;
    stream >> root;
    if (root != ROOT) throw std::runtime_error("transcript root mismatch");
    std::array<std::array<std::uint64_t, 4>, N> values{};
    for (int i = 0; i < N; ++i) {
        std::uint64_t a, b;
        if (!(stream >> a >> b) || a >= (1ULL << 44) || b >= (1ULL << 44)) {
            throw std::runtime_error("invalid syndrome column");
        }
        values[i] = {0, a, b, a ^ b};
    }
    std::uint64_t extra;
    if (stream >> extra) throw std::runtime_error("extra syndrome data");

    std::unordered_map<std::uint64_t, int> single;
    for (int i = 0; i < N; ++i) {
        for (int a = 1; a <= 3; ++a) {
            const auto syndrome = values[i][a];
            if (!syndrome) { emit(digest, {i}, 0, 0); return 0; }
            const auto [it, inserted] = single.emplace(syndrome, i);
            if (!inserted) { emit(digest, {it->second, i}, 0, 0); return 0; }
        }
    }

    std::unordered_map<std::uint64_t, Pair> pairs;
    pairs.reserve(120000);
    std::vector<int> first_three, first_four;
    std::size_t pair_count = 0;
    for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j)
        for (int a = 1; a <= 3; ++a) for (int b = 1; b <= 3; ++b) {
            const auto syndrome = values[i][a] ^ values[j][b];
            ++pair_count;
            if (!syndrome) { emit(digest, {i, j}, pair_count, 0); return 0; }
            const auto one = single.find(syndrome);
            if (one != single.end() && first_three.empty()) {
                first_three = {i, j, one->second};
            }
            const auto [it, inserted] = pairs.emplace(syndrome, Pair{i, j});
            if (!inserted && first_four.empty()) {
                first_four = {i, j, it->second.i, it->second.j};
            }
        }
    if (!first_three.empty()) { emit(digest, first_three, pair_count, 0); return 0; }
    if (!first_four.empty()) { emit(digest, first_four, pair_count, 0); return 0; }

    std::size_t triple_count = 0;
    for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j)
        for (int k = j + 1; k < N; ++k)
            for (int a = 1; a <= 3; ++a) for (int b = 1; b <= 3; ++b)
                for (int c = 1; c <= 3; ++c) {
                    const auto syndrome = values[i][a] ^ values[j][b] ^ values[k][c];
                    ++triple_count;
                    if (!syndrome) { emit(digest, {i, j, k}, pair_count, triple_count); return 0; }
                    const auto it = pairs.find(syndrome);
                    if (it != pairs.end()) {
                        emit(digest, {i, j, k, it->second.i, it->second.j}, pair_count,
                             triple_count);
                        return 0;
                    }
                }
    if (triple_count != TRIPLES) throw std::runtime_error("triple count mismatch");

    std::vector<TripleEntry> triples;
    triples.reserve(TRIPLES);
    for (int i = 0; i < N; ++i) for (int j = i + 1; j < N; ++j)
        for (int k = j + 1; k < N; ++k)
            for (int a = 1; a <= 3; ++a) for (int b = 1; b <= 3; ++b)
                for (int c = 1; c <= 3; ++c) {
                    triples.push_back({values[i][a] ^ values[j][b] ^ values[k][c],
                                       triple_meta(i, j, k, a, b, c)});
                }
    if (triples.size() != TRIPLES) throw std::runtime_error("triple vector size mismatch");
    std::sort(triples.begin(), triples.end(), [](const auto& x, const auto& y) {
        return x.syndrome < y.syndrome;
    });
    for (std::size_t index = 1; index < triples.size(); ++index) {
        if (triples[index - 1].syndrome != triples[index].syndrome) continue;
        const auto left = triple_groups(triples[index - 1].meta);
        const auto right = triple_groups(triples[index].meta);
        emit(digest, {left[0], left[1], left[2], right[0], right[1], right[2]},
             pair_count, triple_count);
        return 0;
    }
    std::cout << "{\"transcript_sha256\":\"" << ROOT << "\",\"syndrome_sha256\":\""
              << digest << "\",\"lower_bound\":7,\"witness\":null,\"pair_entries\":"
              << pair_count << ",\"triple_entries\":" << triple_count << "}\n";
}
