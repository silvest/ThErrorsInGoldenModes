// Build Future A/B from three sector cold chains or a single PVD fit using forecastReplay.
// C++17; no additional numerical library. The model and likelihood are unchanged.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using S = std::string;
using Row = std::map<S, S>;
using State = std::map<S, double>;
using Vec = std::vector<double>;
using Mat = std::vector<Vec>;
const S UL = "BRBsjpsip0";
const std::map<S, S> owners{{"myphid", "P"},  {"myphis", "V"},  {"CKM_gamma", "P"},
                            {"theta_P", "P"}, {"CKM_Vud", "P"}, {"CKM_Vcb", "P"},
                            {"CKM_Vub", "P"}};
const State fixed{{"CKM_Vud", .97432}, {"CKM_Vcb", .04118}, {"CKM_Vub", .00382}};
const std::vector<S> shared{"myphid", "myphis", "CKM_gamma", "theta_P"};
void require(bool ok, const S &why) {
    if (!ok)
        throw std::runtime_error(why);
}
S num(double x) {
    std::ostringstream s;
    s << std::setprecision(17) << x;
    return s.str();
}
double number(const S &s) {
    size_t n = 0;
    double x = std::stod(s, &n);
    require(n == s.size() && std::isfinite(x), "Invalid number: " + s);
    return x;
}
bool flag(const S &s) {
    require(s == "0" || s == "1", "Invalid flag: " + s);
    return s == "1";
}
double wrap(double x) {
    return std::remainder(x, 2 * std::acos(-1.));
}
S canonical(S s) {
    for (const S p : {"BR", "ACP", "C", "S"})
        if (s.rfind(p + "_B", 0) == 0)
            return p + s.substr(p.size() + 1);
    return s;
}
std::vector<S> split(S line) {
    if (!line.empty() && line.back() == '\r')
        line.pop_back();
    std::vector<S> v;
    size_t p = 0;
    for (;;) {
        auto q = line.find('\t', p);
        v.push_back(line.substr(p, q == S::npos ? q : q - p));
        if (q == S::npos)
            break;
        p = q + 1;
    }
    return v;
}
struct Reader {
    std::ifstream f;
    std::vector<S> header;
    std::map<S, size_t> index;
    S path;
    explicit Reader(const fs::path &p) : f(p), path(p.string()) {
        S l;
        require(bool(std::getline(f, l)), "Cannot read " + path);
        header = split(l);
        for (size_t i = 0; i < header.size(); ++i)
            require(index.emplace(header[i], i).second, "Duplicate header: " + header[i]);
    }
    bool next(std::vector<S> &row) {
        S l;
        if (!std::getline(f, l)) {
            require(f.eof(), "Read failure " + path);
            return false;
        }
        row = split(l);
        require(row.size() == header.size(), "Wrong TSV row length in " + path);
        return true;
    }
};
std::vector<Row> table(const fs::path &p) {
    Reader r(p);
    std::vector<Row> out;
    std::vector<S> v;
    while (r.next(v)) {
        Row row;
        for (size_t i = 0; i < v.size(); ++i)
            row.emplace(r.header[i], v[i]);
        out.push_back(std::move(row));
    }
    require(!out.empty(), "Empty table " + p.string());
    return out;
}
std::ofstream output(const fs::path &p) {
    std::ofstream f(p);
    require(bool(f), "Cannot write " + p.string());
    f.exceptions(std::ios::badbit | std::ios::failbit);
    f << std::setprecision(17);
    return f;
}
struct Coord {
    bool angle;
    std::set<S> aliases;
    double central;
};
using Coords = std::map<S, Coord>;
Coords coordinates(const std::vector<Row> &rows) {
    Coords c;
    for (const auto &r : rows) {
        S raw = r.at("observable"), n = canonical(raw);
        bool a = flag(r.at("angle"));
        auto [i, added] = c.emplace(n, Coord{a, {}, number(r.at("central"))});
        require(i->second.angle == a, "Conflicting angle: " + n);
        i->second.aliases.insert(raw);
        require(r.at("multiplicity") == "1", "Duplicate evaluation: " + r.at("block"));
    }
    return c;
}
struct Summary {
    double lo, med, hi;
    bool angle;
};
struct Selected {
    State pars;
    std::map<S, Summary> summaries;
};
double quantile(const Vec &sorted, double p) {
    double k = p * (sorted.size() - 1);
    auto i = size_t(k);
    return sorted[i] + (k - i) * (sorted[std::min(i + 1, sorted.size() - 1)] - sorted[i]);
}
Selected select(const fs::path &prefix, const S &sector, const std::vector<Row> &candidates,
                std::ostream &meta, bool zeroSubleading) {
    auto c = coordinates(table(prefix.string() + "_measurements.tsv"));
    Reader r(prefix.string() + "_predictions.tsv");
    std::set<S> use{"entry", "chain", "iteration", "log_likelihood_stored",
                    "log_likelihood_replayed"};
    std::vector<S> pars;
    for (const auto &n : r.header)
        if (n.rfind("par__", 0) == 0) {
            pars.push_back(n);
            use.insert(n);
        }
    require(!pars.empty(), "No parameter columns");
    for (const auto &[n, x] : c)
        for (const auto &a : x.aliases)
            use.insert("pred__" + a);
    for (const auto &x : candidates)
        if (r.index.count(x.at("column")))
            use.insert(x.at("column"));
    std::vector<std::pair<size_t, Vec *>> cols;
    std::map<S, Vec> d;
    for (const auto &n : use)
        cols.emplace_back(r.index.at(n), &d[n]);
    std::vector<S> row;
    while (r.next(row))
        for (auto [i, v] : cols)
            v->push_back(number(row[i]));
    size_t N = d.at("entry").size();
    require(N >= 10, "Too few replay samples in " + sector);
    std::map<double, size_t> chains;
    double maxdiff = 0;
    for (size_t i = 0; i < N; ++i) {
        ++chains[d.at("chain")[i]];
        double old = d.at("log_likelihood_stored")[i],
               diff = std::abs(d.at("log_likelihood_replayed")[i] - old);
        require(diff <= 1e-5 + 1e-8 * std::abs(old), "Stored likelihood mismatch in " + sector);
        maxdiff = std::max(maxdiff, diff);
    }
    require(chains.size() == 4, "Expected four cold chains in " + sector);
    Selected result;
    Vec dist(N, 0);
    size_t terms = 0;
    auto add = [&](const S &n, const Vec &x, bool angle, bool select) {
        Vec y = x;
        if (angle) {
            double s = 0, c = 0;
            for (double v : x) {
                s += std::sin(v);
                c += std::cos(v);
            }
            double ref = std::atan2(s, c);
            for (double &v : y)
                v = ref + wrap(v - ref);
        }
        Vec sorted = y;
        std::sort(sorted.begin(), sorted.end());
        Summary a{quantile(sorted, .16), quantile(sorted, .5), quantile(sorted, .84), angle};
        result.summaries[n] = a;
        double scale = (a.hi - a.lo) / 2;
        // In ideal truth many CP coordinates are constant up to roundoff.
        // Do not turn that noise into order-one distances.
        const double tolerance = zeroSubleading
            ? 64 * std::numeric_limits<double>::epsilon() * std::max(1., std::abs(a.med))
            : 0.;
        if (select && scale > tolerance) {
            ++terms;
            for (size_t i = 0; i < N; ++i) {
                double z = (y[i] - a.med) / scale;
                dist[i] += z * z;
            }
        }
    };
    for (const auto &[n, x] : c) {
        const auto &base = d.at("pred__" + *x.aliases.begin());
        for (const auto &a : x.aliases) {
            const auto &v = d.at("pred__" + a);
            for (size_t i = 0; i < N; ++i) {
                double delta = v[i] - base[i];
                if (x.angle)
                    delta = wrap(delta);
                require(std::abs(delta) <= 1e-12 + 1e-9 * std::abs(base[i]),
                        "Incompatible alias " + n);
            }
        }
        add(n, base, x.angle, n != UL);
    }
    for (const auto &x : candidates) {
        S n = canonical(x.at("observable")), col = x.at("column");
        if (!result.summaries.count(n) && d.count(col))
            add(n, d.at(col), flag(x.at("angle")), false);
    }
    for (const auto &n : shared)
        add(n, d.at("par__" + n), false, sector == "PVD" || owners.at(n) == sector);
    for (const auto &[n, v] : fixed)
        for (double x : d.at("par__" + n))
            require(std::abs(x - v) <= 1e-12, "CKM not fixed: " + n);
    require(terms > 0, "No varying measured coordinates");
    size_t k = std::min_element(dist.begin(), dist.end()) - dist.begin();
    require(std::isfinite(dist[k]), "Invalid distance");
    for (const auto &n : pars)
        result.pars.emplace(n.substr(5), d.at(n)[k]);
    for (const auto &[chain, count] : chains)
        meta << sector << '\t' << d.at("entry")[k] << '\t' << d.at("chain")[k] << '\t'
             << d.at("iteration")[k] << '\t' << N << '\t' << chain << '\t' << count << '\t'
             << dist[k] / terms << '\t' << maxdiff << '\n';
    return result;
}
Mat zeros(size_t n) {
    return Mat(n, Vec(n, 0));
}
Mat chol(const Mat &a) {
    size_t n = a.size();
    Mat L = zeros(n);
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j <= i; ++j) {
            require(std::isfinite(a[i][j]) &&
                        std::abs(a[i][j] - a[j][i]) <=
                            1e-12 + 1e-10 * std::max(std::abs(a[i][j]), std::abs(a[j][i])),
                    "Invalid matrix symmetry");
            double v = a[i][j];
            for (size_t k = 0; k < j; ++k)
                v -= L[i][k] * L[j][k];
            if (i == j) {
                require(v > 0 && std::isfinite(v), "Matrix not positive definite");
                L[i][j] = std::sqrt(v);
            } else
                L[i][j] = v / L[j][j];
        }
    return L;
}
Mat inverse(const Mat &a) { // Normalize before factorization: BR and CP coordinates have very
                            // different units.
    size_t n = a.size();
    Vec d(n);
    Mat scaled = zeros(n);
    for (size_t i = 0; i < n; ++i) {
        require(a[i][i] > 0, "Nonpositive diagonal");
        d[i] = 1 / std::sqrt(a[i][i]);
    }
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            scaled[i][j] = a[i][j] * d[i] * d[j];
    Mat L = chol(scaled), invL = zeros(n), result = zeros(n);
    for (size_t j = 0; j < n; ++j)
        for (size_t i = j; i < n; ++i) {
            double x = i == j ? 1. : 0.;
            for (size_t k = j; k < i; ++k)
                x -= L[i][k] * invL[k][j];
            invL[i][j] = x / L[i][i];
        }
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j <= i; ++j) {
            double x = 0;
            for (size_t k = i; k < n; ++k)
                x += invL[k][i] * invL[k][j];
            result[i][j] = result[j][i] = x * d[i] * d[j];
        }
    return result;
}
struct Combined {
    Coords c;
    std::vector<S> names;
    Mat cov;
};
Combined combine(const fs::path &prefix) {
    auto audit = table(prefix.string() + "_measurements.tsv");
    auto c = coordinates(audit);
    std::map<S, std::vector<S>> blocks;
    std::map<S, size_t> index;
    std::vector<S> names;
    for (const auto &[n, x] : c) {
        require(!owners.count(n), "Shared parameter is direct measurement: " + n);
        index[n] = names.size();
        names.push_back(n);
    }
    for (const auto &r : audit)
        blocks[r.at("block")].push_back(r.at("observable"));
    std::map<S, std::map<std::pair<S, S>, double>> entries;
    for (const auto &r : table(prefix.string() + "_precision.tsv"))
        require(entries[r.at("block")]
                    .emplace(std::make_pair(r.at("row"), r.at("col")), number(r.at("precision")))
                    .second,
                "Repeated precision entry");
    require(entries.size() == blocks.size(), "Precision block mismatch");
    Mat P = zeros(names.size());
    for (const auto &[b, raw] : blocks) {
        auto n = raw.size();
        auto &e = entries.at(b);
        require(std::set<S>(raw.begin(), raw.end()).size() == n && e.size() == n * n,
                "Invalid precision schema: " + b);
        Mat local = zeros(n);
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                local[i][j] = e.at({raw[i], raw[j]});
        inverse(local);
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                P[index.at(canonical(raw[i]))][index.at(canonical(raw[j]))] += local[i][j];
    }
    std::cout << blocks.size() << " active blocks, " << names.size() << " unique coordinates\n";
    return {c, names, inverse(P)};
}
struct Measurement {
    S name, col, origin;
    double center, sigma;
    bool angle;
};
struct Dataset {
    std::vector<Measurement> rows;
    Mat corr, precision;
};
Dataset make_dataset(const Combined &b, const Row &ref, const std::vector<Row> &candidates,
                     double factor, bool futureB, bool zeroSubleading = false) {
    Dataset d;
    size_t n = b.names.size();
    d.corr = zeros(n);
    Vec sig(n);
    for (size_t i = 0; i < n; ++i)
        sig[i] = std::sqrt(b.cov[i][i]);
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            d.corr[i][j] = b.cov[i][j] / sig[i] / sig[j];
    for (size_t i = 0; i < n; ++i) {
        const auto &name = b.names[i];
        const auto &x = b.c.at(name);
        S col = "pred__" + *x.aliases.begin();
        double v = number(ref.at(col));
        for (const auto &a : x.aliases) {
            double delta = number(ref.at("pred__" + a)) - v;
            if (x.angle)
                delta = wrap(delta);
            require(std::abs(delta) <= 1e-12 + 1e-9 * std::abs(v), "Joint alias mismatch: " + name);
        }
        Measurement m{name, col, "existing", v, sig[i] / factor, x.angle};
        if (name == UL) {
            m.center = x.central;
            m.sigma = sig[i];
            m.origin = "retained_upper_limit_proxy";
            for (size_t j = 0; j < n; ++j)
                if (i != j)
                    require(std::abs(d.corr[i][j]) <= 1e-12, "Correlated upper-limit proxy");
        }
        d.rows.push_back(m);
    }
    if (futureB)
        for (const auto &r : candidates) {
            S name = canonical(r.at("observable")), col = r.at("column"), typ = r.at("error_type");
            // Validate the actual prediction before checking the label against measured coordinates.
            require((col.rfind("obs__", 0) == 0 && canonical(col.substr(5)) == name) ||
                        (col.rfind("pred__", 0) == 0 && canonical(col.substr(6)) == name),
                    "Candidate column " + col + " does not match observable " + name);
            require(!owners.count(name) && r.at("reason").find("REVIEW ONLY") == S::npos,
                    "Unapproved candidate: " + name);
            // Both rates vanish without EWP and lambda_u. Keep the existing
            // pi0 upper limit and omit measurements that require a signal.
            if (zeroSubleading && (name.find("Bsjpsip0") != S::npos ||
                                    name.find("Bsjpsirho0") != S::npos)) {
                std::cout << "Skipping Future B candidate with zero signal: " << name << '\n';
                continue;
            }
            double v = number(ref.at(col)), err = number(r.at("error")),
                   floor = number(r.at("floor"));
            require(err > 0 && floor >= 0 && (typ == "absolute" || (typ == "relative" && v >= 0)),
                    "Invalid candidate: " + name);
            Measurement m{name,
                          col,
                          "new_independent_assumption",
                          v,
                          std::max(floor, typ == "relative" ? err * std::abs(v) : err),
                          flag(r.at("angle"))};
            auto it = std::find_if(d.rows.begin(), d.rows.end(),
                                   [&](const auto &a) { return a.name == name; });
            if (it != d.rows.end()) {
                require(name == UL, "Candidate already measured: " + name);
                m.origin = "hypothetical_detection";
                *it = m;
            } else {
                d.rows.push_back(m);
                for (auto &row : d.corr)
                    row.push_back(0);
                d.corr.emplace_back(d.rows.size(), 0);
                d.corr.back().back() = 1;
            }
        }
    std::set<S> keys;
    for (const auto &m : d.rows)
        require(m.sigma > 0 && std::isfinite(m.sigma) && keys.insert(m.col).second,
                "Invalid sigma or repeated prediction: " + m.name);
    d.precision = inverse(d.corr);
    inverse(d.precision);
    return d;
}
void write_dataset(const fs::path &p, const Dataset &d) {
    auto f = output(p.string() + ".dat"), t = output(p.string() + ".tsv"),
         c = output(p.string() + "_covariance.tsv");
    f << d.rows.size() << '\n';
    t << "observable\tcolumn\tcenter\tsigma\torigin\tangle\n";
    c << "observable";
    for (const auto &m : d.rows) {
        f << m.col << ' ' << m.center << ' ' << m.sigma << ' ' << m.angle << '\n';
        t << m.name << '\t' << m.col << '\t' << m.center << '\t' << m.sigma << '\t' << m.origin
          << '\t' << m.angle << '\n';
        c << '\t' << m.name;
    }
    c << '\n';
    for (size_t i = 0; i < d.rows.size(); ++i) {
        c << d.rows[i].name;
        for (size_t j = 0; j < d.rows.size(); ++j) {
            if (j)
                f << ' ';
            f << d.precision[i][j];
            c << '\t' << d.corr[i][j] * d.rows[i].sigma * d.rows[j].sigma;
        }
        f << '\n';
        c << '\n';
    }
}
void state_file(const fs::path &p, const State &state) {
    auto f = output(p);
    for (const auto &[n, v] : state)
        f << n << '\t' << v << '\n';
}
S quote(const S &x) {
    S q = "'";
    for (char c : x)
        q += c == '\'' ? "'\\''" : S(1, c);
    return q + "'";
}
void run(const std::vector<S> &args, const fs::path &log) {
    S cmd;
    for (const auto &x : args)
        cmd += quote(x) + " ";
    cmd += "> " + quote(log.string()) + " 2>&1";
    std::cout << cmd << std::endl;
    require(std::system(cmd.c_str()) == 0, "Command failed; see " + log.string());
}
void verify(const Dataset &d, const Row &r, bool center, std::ostream &log) {
    Vec z;
    for (const auto &m : d.rows) {
        double delta = number(r.at(m.col)) - m.center;
        if (m.angle)
            delta = wrap(delta);
        z.push_back(delta / m.sigma);
        if (center && m.origin != "retained_upper_limit_proxy")
            require(std::abs(z.back()) <= 1e-7, "Closure failed: " + m.name);
    }
    // Evaluate through the covariance Cholesky, independently of the inverse used by the model.
    auto L = chol(d.corr);
    Vec y(z.size());
    for (size_t i = 0; i < z.size(); ++i) {
        double v = z[i];
        for (size_t j = 0; j < i; ++j)
            v -= L[i][j] * y[j];
        y[i] = v / L[i][i];
    }
    double expected = -.5 * std::inner_product(y.begin(), y.end(), y.begin(), 0.),
           actual = number(r.at("log_likelihood_experimental_future"));
    double old = number(r.at("log_likelihood_replayed")) -
                 number(r.at("log_likelihood_experimental_old")),
           now = number(r.at("log_likelihood_future")) - actual;
    require(std::abs(expected - actual) <= 1e-8 + 1e-10 * std::abs(actual),
            "Experimental likelihood mismatch");
    require(std::abs(old - now) < 1e-8, "Nonexperimental likelihood changed");
    log << "PASS: experimental logL difference=" << std::abs(expected - actual)
        << ", constraint difference=" << std::abs(old - now) << '\n';
}
struct Dat {
    std::vector<Measurement> rows;
    Mat precision;
};
Dat read_dat(const fs::path &p) {
    std::ifstream f(p);
    size_t n = 0;
    require(bool(f >> n) && n > 0 && n <= 1000, "Invalid dat: " + p.string());
    Dat d;
    for (size_t i = 0; i < n; ++i) {
        Measurement m;
        int angle = -1;
        require(bool(f >> m.col >> m.center >> m.sigma >> angle) && std::isfinite(m.center) &&
                    std::isfinite(m.sigma) && m.sigma > 0 && (angle == 0 || angle == 1),
                "Invalid measurement in " + p.string());
        m.angle = angle;
        d.rows.push_back(m);
    }
    d.precision = zeros(n);
    for (auto &row : d.precision)
        for (double &v : row)
            require(bool(f >> v) && std::isfinite(v), "Invalid precision in " + p.string());
    S extra;
    require(!(f >> extra), "Trailing dataset content");
    return d;
}
void compare(const fs::path &old, const fs::path &now) {
    auto states = [](const fs::path &p) {
        std::ifstream f(p);
        State s;
        S n;
        double v;
        while (f >> n >> v)
            require(std::isfinite(v) && s.emplace(n, v).second, "Invalid state");
        require(f.eof() && !s.empty(), "Missing state " + p.string());
        return s;
    };
    auto a = states(old / "reference_state.tsv"), b = states(now / "reference_state.tsv");
    require(a.size() == b.size(), "Reference state size changed");
    for (auto [n, v] : a)
        require(std::abs(v - b.at(n)) <= 1e-12 + 1e-12 * std::abs(v),
                "Reference parameter changed: " + n);
    for (const S sc : {"A", "B"}) {
        auto x = read_dat(old / ("Future" + sc + ".dat")),
             y = read_dat(now / ("Future" + sc + ".dat"));
        require(x.rows.size() == y.rows.size(), "Dataset count changed: " + sc);
        double mc = 0, ms = 0, mp = 0;
        for (size_t i = 0; i < x.rows.size(); ++i) {
            const auto &u = x.rows[i];
            const auto &v = y.rows[i];
            require(u.col == v.col && u.angle == v.angle, "Coordinate changed: " + u.col);
            double delta = v.center - u.center;
            if (u.angle)
                delta = wrap(delta);
            mc = std::max(mc, std::abs(delta / u.sigma));
            ms = std::max(ms, std::abs(v.sigma / u.sigma - 1));
            for (size_t j = 0; j < x.rows.size(); ++j)
                mp = std::max(mp, std::abs(x.precision[i][j] - y.precision[i][j]) /
                                      std::max(1., std::abs(x.precision[i][j])));
        }
        require(mc <= 1e-7 && ms <= 1e-9 && mp <= 1e-9, "Numerical dataset mismatch: " + sc);
        std::cout << "PASS Future" << sc << ": " << x.rows.size()
                  << " coordinates; max center difference/sigma=" << mc
                  << ", relative sigma difference=" << ms << ", scaled precision difference=" << mp
                  << '\n';
    }
}
void self_test() {
    auto near = [](double a, double b) {
        require(std::abs(a - b) <= 1e-12 * std::max({std::abs(a), std::abs(b), 1e-12}),
                "Self-test numerical mismatch");
    };
    Mat cov{{1e-10, 0, 0}, {0, .04, .01}, {0, .01, .09}};
    auto p = inverse(cov);
    auto v = inverse(p);
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j)
            near(cov[i][j], v[i][j]);
    near(wrap(2 * std::acos(-1.) + .1), .1);
    near(quantile({0, 1, 2, 3}, .16), .48);
    Combined c{{{UL, {false, {UL}, 0.}},
                {"CBdjpsik0s", {false, {"CBdjpsik0s"}, 0.}},
                {"SBdjpsik0s", {false, {"SBdjpsik0s"}, 0.}}},
               {UL, "CBdjpsik0s", "SBdjpsik0s"},
               cov};
    Row ref{{"pred__" + UL, "0.000002"},
            {"pred__CBdjpsik0s", "0.01"},
            {"pred__SBdjpsik0s", "0.7"},
            {"obs__C_Bdjpsik0s", "0.01"},
            {"obs__myphis", "-0.037"},
            {"obs__BR_Bsjpsip0", "0.000002"},
            {"obs__BR_Bsjpsiom", "0.00001"}};
    std::vector<Row> candidates{{{"observable", UL},
                                 {"column", "obs__BR_Bsjpsip0"},
                                 {"error_type", "relative"},
                                 {"error", "0.3"},
                                 {"floor", "1e-8"},
                                 {"reason", "detection"},
                                 {"angle", "0"}},
                                {{"observable", "BRBsjpsiom"},
                                 {"column", "obs__BR_Bsjpsiom"},
                                 {"error_type", "relative"},
                                 {"error", "0.3"},
                                 {"floor", "1e-9"},
                                 {"reason", "new"},
                                 {"angle", "0"}}};
    auto A = make_dataset(c, ref, candidates, 3, false),
         B = make_dataset(c, ref, candidates, 3, true);
    require(A.rows.size() == 3 && B.rows.size() == 4, "Self-test counts");
    near(A.rows[0].center, 0);
    near(A.rows[0].sigma, 1e-5);
    near(B.rows[0].center, 2e-6);
    near(B.rows[0].sigma, 6e-7);
    near(A.rows[1].sigma, .2 / 3);
    near(B.rows[3].sigma, 3e-6);
    auto idealRef = ref;
    idealRef["obs__BR_Bsjpsip0"] = "0";
    auto idealB = make_dataset(c, idealRef, candidates, 3, true, true);
    require(idealB.rows[0].origin == "retained_upper_limit_proxy", "Ideal pi0 upper limit lost");
    near(idealB.rows[0].sigma, A.rows[0].sigma);
    near(idealB.rows[3].center, B.rows[3].center);
    near(A.corr[1][2], .01 / (.2 * .3));
    near(B.corr[1][2], A.corr[1][2]);
    for (const S col : {"obs__C_Bdjpsik0s", "obs__myphis"}) {
        auto candidate = candidates.back();
        candidate["observable"] = "CBdjpsieta";
        candidate["column"] = col;
        candidate["error_type"] = "absolute";
        try {
            make_dataset(c, ref, {candidate}, 3, true);
        } catch (const std::runtime_error &) {
            continue;
        }
        throw std::runtime_error("Self-test accepted mislabeled candidate column " + col);
    }
    bool rejected = false;
    try {
        inverse({{1., 2.}, {2., 1.}});
    } catch (const std::runtime_error &) {
        rejected = true;
    }
    require(rejected, "Self-test failed to reject non-positive matrix");
    std::cout << "PASS: matrix, quantile, periodic residual, Future A/B and invalid matrix tests\n";
}
int main(int argc, char **argv) {
    try {
        if (argc == 2 && S(argv[1]) == "--self-test") {
            self_test();
            return 0;
        }
        if (argc == 4 && S(argv[1]) == "--compare") {
            compare(argv[2], argv[3]);
            return 0;
        }
        if (argc == 1 || (argc == 2 && S(argv[1]) == "--help")) {
            std::cout << "forecastBuild --ponly P.root --vonly V.root --donly D.root --out DIR "
                         "--ewp 0.03 [--replay PATH --candidate-file PATH --stride 10 --factor 3 "
                         "--su3 0.3 --cms-inputs published|pas --scenario both --shared-centers sample]\nforecastBuild "
                         "--compare OLD_DIR NEW_DIR\nforecastBuild --pvd PVD.root --zero-subleading yes|no --out DIR --ewp 0.03 [other options]\nforecastBuild --self-test\n";
            return argc == 1 ? 1 : 0;
        }
        std::map<S, S> opt{
            {"--replay", (fs::absolute(argv[0]).parent_path() / "forecastReplay").string()},
            {"--candidate-file", "futureB_candidates_Dupdated.tsv"},
            {"--stride", "10"},
            {"--factor", "3"},
            {"--su3", "0.3"},
            {"--cms-inputs", "published"},
            {"--scenario", "both"},
            {"--shared-centers", "sample"},
            {"--pvd", ""},
            {"--zero-subleading", "no"},
            {"--ponly", ""},
            {"--vonly", ""},
            {"--donly", ""},
            {"--out", ""},
            {"--ewp", ""}};
        std::set<S> given;
        for (int i = 1; i < argc; i += 2) {
            S k = argv[i];
            require(i + 1 < argc && opt.count(k) && given.insert(k).second,
                    "Unknown, repeated or incomplete option: " + k);
            opt[k] = argv[i + 1];
        }
        const bool full = !opt.at("--pvd").empty();
        const bool zero = opt.at("--zero-subleading") == "yes";
        require(zero || opt.at("--zero-subleading") == "no", "Expected yes or no");
        require(!zero || full, "Restricted run requires --pvd");
        for (const S k : {"--out", "--ewp"})
            require(!opt.at(k).empty(), "Missing " + k);
        for (const S k : {"--ponly", "--vonly", "--donly"})
            require(full ? opt.at(k).empty() : !opt.at(k).empty(), "Conflicting or missing " + k);
        double factor = number(opt.at("--factor")), su3 = number(opt.at("--su3")),
               ewp = number(opt.at("--ewp")), stride = number(opt.at("--stride"));
        S scenario = opt.at("--scenario"), center = opt.at("--shared-centers");
        const S cms = opt.at("--cms-inputs");
        require(cms == "published" || cms == "pas", "--cms-inputs must be published or pas");
        require(factor > 1 && su3 > 0 && ewp >= 0 && stride >= 1 && stride == std::floor(stride) &&
                    stride <= 1e12 && (scenario == "both" || scenario == "A" || scenario == "B") &&
                    (center == "sample" || center == "median"),
                "Invalid settings");
        fs::path out = fs::absolute(opt.at("--out")), replay = fs::absolute(opt.at("--replay")),
                 cand = fs::absolute(opt.at("--candidate-file"));
        require(fs::is_regular_file(replay), "Missing forecastReplay");
        std::map<S, fs::path> inputs;
        if (full) inputs = {{"PVD", fs::absolute(opt.at("--pvd"))}};
        else inputs = {{"P", fs::absolute(opt.at("--ponly"))},
                       {"V", fs::absolute(opt.at("--vonly"))},
                       {"D", fs::absolute(opt.at("--donly"))}};
        require(!full || center == "sample", "Full PVD reference must be one actual sample");
        for (const auto &[s, p] : inputs)
            require(fs::is_regular_file(p), "Missing chain: " + p.string());
        std::vector<Row> candidates;
        std::set<S> seen;
        for (auto r : table(cand))
            if (flag(r.at("enabled"))) {
                require(seen.insert(canonical(r.at("observable"))).second, "Duplicate candidate");
                candidates.push_back(std::move(r));
            }
        require(!fs::exists(out) && fs::create_directories(out),
                "Output directory already exists or could not be created");
        auto execute = [&](std::vector<S> args, const fs::path &log) {
            args.insert(args.begin(), replay.string());
            // Use one decay model for chain replay, reference and closure checks.
            if (zero) args.push_back("--zero-subleading");
            args.insert(args.end(), {"--ewp", num(ewp), "--su3", num(su3), "--su3-weight", "abs",
                                     "--cms-inputs", cms});
            run(args, log);
        };
        std::map<S, Selected> selected;
        State joint;
        std::map<S, S> source;
        auto meta = output(out / "selected_samples.tsv");
        meta << "sector\tentry\tselected_chain\titeration\tn_samples\tchain\tn_per_chain\tmean_"
                "standardized_distance2\tmax_logL_difference\n";
        for (const S& s : (full ? std::vector<S>{"PVD"} : std::vector<S>{"P", "V", "D"})) {
            auto prefix = out / s;
            execute({inputs.at(s).string(), prefix.string(), "--sectors", s, "--stride", num(stride)},
                    out / (s + ".log"));
            selected[s] = select(prefix, s, candidates, meta, zero);
            for (const auto &[n, v] : selected[s].pars) {
                if (!full && owners.count(n) && owners.at(n) != s)
                    continue;
                require(joint.emplace(n, v).second, "Unexpected shared parameter: " + n);
                source[n] = s;
            }
        }
        for (const auto &[n, s] : owners)
            require(joint.count(n), "Missing shared parameter " + n);
        if (center == "median")
            for (const S n : {"myphid", "myphis"})
                joint[n] = selected.at(owners.at(n)).summaries.at(n).med;
        auto state = out / "reference_state.tsv", shift = out / "reference_shift.tsv";
        state_file(state, joint);
        State moved = joint;
        for (const S n : {"myphid", "myphis"})
            moved[n] += moved[n] < 1.56 ? .001 : -.001;
        state_file(shift, moved);
        auto pars = output(out / "reference_parameters.tsv");
        pars << "parameter\tvalue\tsource_sector\n";
        for (auto [n, v] : joint)
            pars << n << '\t' << v << '\t' << source.at(n) << '\n';
        auto prefix = out / "PVD_reference";
        execute({state.string(), prefix.string(), "--joint-state"}, out / "PVD_reference.log");
        auto ref = table(prefix.string() + "_predictions.tsv");
        require(ref.size() == 1, "Expected one reference row");
        auto combined = combine(prefix);
        if (full) {
            for (const auto& [name, value] : joint)
                require(std::abs(number(ref[0].at("par__" + name)) - value) <= 1e-12, "Reference parameter mismatch: " + name);
        }
        auto diag = output(out / "center_diagnostics.tsv");
        diag << "scenario\tobservable\tsector\tjoint_center\tq16\tq50\tq84\tshift_in_future_"
                "sigma\torigin\n";
        std::vector<S> datasets;
        for (const S sc : {"A", "B"})
            if (scenario == "both" || scenario == sc) {
                auto p = out / ("Future" + sc);
                auto d = make_dataset(combined, ref[0], candidates, factor, sc == "B", zero);
                write_dataset(p, d);
                datasets.push_back(p.string() + ".dat");
                for (const auto &m : d.rows)
                    for (const auto &[s, sel] : selected)
                        if (sel.summaries.count(m.name)) {
                            auto a = sel.summaries.at(m.name);
                            double delta = m.center - a.med;
                            if (a.angle)
                                delta = wrap(delta);
                            diag << sc << '\t' << m.name << '\t' << s << '\t' << m.center << '\t'
                                 << a.lo << '\t' << a.med << '\t' << a.hi << '\t' << delta / m.sigma
                                 << '\t' << m.origin << '\n';
                        }
                for (const S label : {"center", "shift"}) {
                    auto check = out / ("check_" + sc + "_" + label);
                    execute({(label == "center" ? state : shift).string(), check.string(),
                             "--joint-state", "--check-future", p.string() + ".dat"},
                            check.string() + ".log");
                    auto rows = table(check.string() + "_predictions.tsv");
                    require(rows.size() == 1, "Expected one check row");
                    auto log = output(out / ("verify_" + sc + "_" + label + ".log"));
                    verify(d, rows[0], label == "center", log);
                }
                std::cout << "PASS Future" << sc << ": " << d.rows.size() << " coordinates\n";
            }
        for (const auto &n : shared)
            for (const auto &[s, sel] : selected) {
                auto a = sel.summaries.at(n);
                diag << "reference\t" << n << '\t' << s << '\t' << joint.at(n) << '\t' << a.lo
                     << '\t' << a.med << '\t' << a.hi << "\t\towner=" << source.at(n) << '\n';
            }
        auto settings = output(out / "settings.tsv");
        settings << "setting\tvalue\n";
        for (auto [k, v] : opt)
            settings << k << '\t' << v << '\n';
        settings << "su3_weight\tabs\nCKM_fixed_except_gamma\t1\n";
        if (zero)
            settings << "EWP_fixed_zero\t1\nzero_signal_modes\tBsjpsip0,Bsjpsirho0\n";
        // SHA-256 provenance, using the standard Linux utility rather than a new library.
        std::vector<S> hashes{"sha256sum", fs::absolute(argv[0]).string(), replay.string(),
                              cand.string()};
        for (auto [s, p] : inputs)
            hashes.push_back(p.string());
        hashes.insert(hashes.end(), datasets.begin(), datasets.end());
        hashes.push_back(state.string());
        run(hashes, out / "SHA256SUMS");
        std::cout << "PASS: datasets generated and verified in " << out << "\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "ERROR: " << e.what() << '\n';
        return 1;
    }
}
