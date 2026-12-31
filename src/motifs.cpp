// Serial count engine. The R front end supplies compressed columns and draws.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
static_assert(std::numeric_limits<int>::max() >= 2147483647);
using Integer = std::int64_t;
using Counts = std::array<Integer, 4>; // edges, wedges, triangles, three-stars

Integer wedges(Integer d) { return d * (d - 1) / 2; }
Integer stars(Integer d) { return d * (d - 1) * (d - 2) / 6; }

void require(bool ok, const char *reason) {
    if (!ok)
        throw std::runtime_error(reason);
}

int read_int() {
    int value;
    if (!(std::cin >> value))
        throw std::runtime_error("expected an integer");
    return value;
}

struct Graph {
    int n;
    std::vector<int> start, degree, mark, target, next;
    explicit Graph(int size) : n(size), start(n, -1), degree(n), mark(n, -1) {}
    void reset() {
        std::fill(start.begin(), start.end(), -1);
        std::fill(degree.begin(), degree.end(), 0);
        std::fill(mark.begin(), mark.end(), -1);
        next.clear();
        target.clear();
    }
    // Each undirected edge is inserted once in sample-index order.
    void add(int a, int b) {
        if (a > b)
            std::swap(a, b);
        degree[a]++;
        degree[b]++;
        next.push_back(start[a]);
        start[a] = static_cast<int>(target.size());
        target.push_back(b);
    }
    Counts count() {
        Counts totals = {static_cast<Integer>(target.size()), 0, 0, 0};
        for (int v = 0; v < n; v++) {
            totals[1] += wedges(degree[v]);
            totals[3] += stars(degree[v]);
            for (int q = start[v]; q != -1; q = next[q])
                mark[target[q]] = v;
            // A triangle appears through its unique increasing path v<u<w.
            for (int q = start[v]; q != -1; q = next[q]) {
                const int u = target[q];
                for (int r = start[u]; r != -1; r = next[r]) {
                    if (mark[target[r]] == v)
                        totals[2]++;
                }
            }
        }
        return totals;
    }
};

void run() {
    const int n = read_int();
    const int nz = read_int();
    const int k = read_int();
    const int reps = read_int();
    require(n > 0 && n <= 10000000 && nz >= 0 && nz <= 2147483647,
            "invalid graph dimensions");
    require(k > 0 && k <= 15000 && k <= n && reps > 0 && reps <= 50000000 / k,
            "invalid draw dimensions");

    std::vector<int> p(n + 1), rows;
    for (int &offset : p)
        offset = read_int();
    require(p[0] == 0 && p[n] == nz && std::is_sorted(p.begin(), p.end()),
            "invalid column offsets");
    for (int v = 0; v < n; v++) {
        int prev = -1;
        for (int j = p[v]; j < p[v + 1]; j++) {
            const int u = read_int();
            require(prev < u && u < n && u != v, "expected a sorted, simple graph");
            rows.push_back(u);
            prev = u;
        }
    }
    for (int v = 0; v < n; v++) {
        for (int j = p[v]; j < p[v + 1]; j++) {
            const int u = rows[j];
            require(std::binary_search(rows.begin() + p[u], rows.begin() + p[u + 1], v),
                    "graph is asymmetric");
        }
    }

    Graph g(k);
    std::vector<int> rank(n, -1), draw(k);
    for (int r = 0; r < reps; r++) {
        g.reset();
        for (int l = 0; l < k; l++) {
            const int id = read_int();
            require(id > 0 && id <= n && rank[id - 1] == -1,
                    "invalid or repeated vertex");
            draw[l] = id - 1;
            rank[draw[l]] = l;
        }
        for (int l = 0; l < k; l++) {
            const int v = draw[l];
            for (int j = p[v]; j < p[v + 1] && rows[j] < v; j++) {
                const int other = rank[rows[j]];
                if (other >= 0)
                    g.add(other, l);
            }
        }
        const auto c = g.count();
        std::cout << c[0] << ' ' << c[1] << ' ' << c[2] << ' ' << c[3] << '\n';
        for (int v : draw)
            rank[v] = -1;
    }
    std::cin >> std::ws;
    require(std::cin.eof() && !std::cin.bad(), "trailing data or read error");
    require(static_cast<bool>(std::cout.flush()), "write error");
}
} // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        run();
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "motifs: " << error.what() << '\n';
        return 1;
    }
}
