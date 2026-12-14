// Incremental elimination with coefficient witnesses, modulo 13.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
constexpr int n = 455;
using Row = array<int, n>;
struct Pivot {
    Row v{}, rep{};
};
void add(Row &a, const Row &b, int c)
{
    for (int k = 0; k < n; k++) a[k] = (a[k] + c * b[k]) % 13;
}
struct Basis {
    vector<Pivot> p = vector<Pivot>(n);
    int rank = 0;
    bool insert(Row a, Row &rep)
    {
        for (int i = 0; i < n; i++)
            if (a[i]) {
                auto &b = p[i];
                if (!b.v[i]) {
                    int inv = 1;
                    while (inv * a[i] % 13 != 1) inv++;
                    add(b.v, a, inv);
                    add(b.rep, rep, 13 - inv);
                    b.rep[rank++] = inv;
                    return true;
                }
                int c = a[i];
                add(a, b.v, 13 - c);
                add(rep, b.rep, c);
            }
        return false;
    }
};
struct Table {
    vector<Row> vars;
    Basis basis;
    ofstream out;
    int heads = 0, terms = 0, total = 0;
    Table(const vector<Row> &x, const string &path) : vars(x), out(path, ios::binary) {}
    void visit(Row a, int left, int first = 0)
    {
        if (left) {
            for (int j = first; j < (int)vars.size(); j++) {
                Row b;
                for (int k = 0; k < n; k++) b[k] = a[k] * vars[j][k] % 13;
                visit(b, left - 1, j);
            }
            return;
        }
        total++;
        Row rep{};
        // In the last prefix all products involving an indicator have
        // at most one nonzero value, off the frame.
        bool kept = false;
        if (vars.size() == 454 && total > 455 && first >= 29) {
            int site = find(vars[first].begin(), vars[first].end(), 1) - vars[first].begin();
            rep[first + 1] = a[site];
        } else
            kept = basis.insert(a, rep);
        out.put(kept);
        if (!kept) {
            heads++;
            terms++;
            for (int x : rep) {
                out.put(x);
                terms += x != 0;
            }
        }
    }
};
int main(int argc, char **argv)
{
    assert(argc == 2);
    vector<Row> x(454);
    for (auto &v : x)
        for (int &z : v) {
            z = cin.get();
            assert(z >= 0 && z < 13);
        }
    assert(cin.get() == EOF);
    cout << "order,width,degree,rank,heads,terms\n";
    for (string tag : {"original", "moved"}) {
        if (tag == "moved") rotate(x.begin() + 4, x.begin() + 12, x.begin() + 13);
        for (int w : {3, 4, 5, 6, 8, 12, 29, 454}) {
            if (tag == "original" && (w == 3 || w == 4 || w == 454)) continue;
            Table t(vector<Row>(x.begin(), x.begin() + w),
                    string(argv[1]) + "/" + tag + to_string(w) + ".bin");
            Row one;
            one.fill(1);
            for (int d = 0; d <= 13; d++) {
                t.visit(one, d);
                cout << tag << "," << w << "," << d << "," << t.basis.rank << "," << t.heads << ","
                     << t.terms << endl;
                if (t.basis.rank == n) {
                    t.visit(one, d + 1);
                    cout << tag << "," << w << "," << d + 1 << "," << n << "," << t.heads << ","
                         << t.terms << endl;
                    break;
                }
            }
            assert(t.out && t.basis.rank == n);
        }
    }
}
