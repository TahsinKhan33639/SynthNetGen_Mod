// pipeline_math: the small numeric helpers the pipeline scripts used to run as
// inline python3 snippets (displ, rseas_with_config, unit_rmse,
// log_error_summary, read_single_eigenvalue, evc_eigenvalue_gate).
//
// Output is byte-identical to those snippets under CPython 3.12:
//  - numbers are parsed with strtod and printed like format(x, ".17g")
//    (both correctly rounded; NaN prints as "nan" like Python);
//  - log, pow(x, 2) and sqrt call the same libm functions CPython uses;
//  - sum() is replicated exactly, including CPython 3.12's Neumaier
//    compensation, and max() keeps the first maximum like Python.
// A python3 start costs ~16 ms; this binary starts in ~1 ms.
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

namespace {

struct Fail : runtime_error {
    using runtime_error::runtime_error;
};

double parse_double(const string& text) {
    const char* begin = text.c_str();
    char* end = nullptr;
    errno = 0;
    const double value = strtod(begin, &end);
    if (end == begin || *end != '\0') {
        throw Fail("could not convert string to float: '" + text + "'");
    }
    return value;
}

long parse_long(const string& text) {
    const char* begin = text.c_str();
    char* end = nullptr;
    const long value = strtol(begin, &end, 10);
    if (end == begin || *end != '\0') throw Fail("invalid integer: '" + text + "'");
    return value;
}

vector<string> tokens_of(const string& path) {
    ifstream input(path);
    if (!input) throw Fail("No such file or directory: '" + path + "'");
    vector<string> tokens;
    string token;
    while (input >> token) tokens.push_back(token);
    return tokens;
}

vector<double> floats_of(const string& path) {
    vector<double> values;
    for (const string& token : tokens_of(path)) values.push_back(parse_double(token));
    return values;
}

// format(value, ".17g")
string g17(double value) {
    if (std::isnan(value)) return "nan";
    if (std::isinf(value)) return value < 0 ? "-inf" : "inf";
    char buffer[64];
    snprintf(buffer, sizeof buffer, "%.17g", value);
    return buffer;
}

// CPython 3.12 builtin sum() over floats with the default start 0: the
// first item is added to int 0 (so -0.0 becomes 0.0), then Neumaier
// compensated summation, then the compensation is added once at the end.
double py_sum(const vector<double>& items) {
    if (items.empty()) return 0.0;
    double total = 0.0 + items[0];
    double compensation = 0.0;
    for (size_t i = 1; i < items.size(); ++i) {
        const double x = items[i];
        const double t = total + x;
        if (fabs(total) >= fabs(x)) compensation += (total - t) + x;
        else compensation += (x - t) + total;
        total = t;
    }
    if (compensation != 0.0 && std::isfinite(compensation)) total += compensation;
    return total;
}

double safe_log(double value, double log_floor) {
    return value > 0.0 ? log(value) : log_floor;
}

// displ A B OUT LOG_FLOOR DIM: write log(A)-log(B) per coordinate.
void displ(const vector<string>& a) {
    if (a.size() != 5) throw Fail("usage: displ A B OUT LOG_FLOOR DIM");
    const double log_floor = parse_double(a[3]);
    const long dimension = parse_long(a[4]);
    const vector<double> A = floats_of(a[0]), B = floats_of(a[1]);
    if ((long)A.size() != dimension || (long)B.size() != dimension) {
        throw Fail("Expected exactly " + to_string(dimension) +
                   " graphlet-frequency values; got " + to_string(A.size()) +
                   " and " + to_string(B.size()));
    }
    string line;
    for (long i = 0; i < dimension; ++i) {
        if (i) line += ' ';
        line += g17(safe_log(A[i], log_floor) - safe_log(B[i], log_floor));
    }
    ofstream output(a[2]);
    output << line << '\n';
    if (!output) throw Fail("cannot write " + a[2]);
}

// rseas A B E DIM W1..WD: two-branch RSEAS score.
void rseas(const vector<string>& a) {
    if (a.size() < 4) throw Fail("usage: rseas A B E DIM W1..WD");
    const double error_range = parse_double(a[2]);
    const long dimension = parse_long(a[3]);
    vector<double> weights;
    for (size_t i = 4; i < a.size(); ++i) weights.push_back(parse_double(a[i]));
    const vector<double> A = floats_of(a[0]), B = floats_of(a[1]);
    if ((long)A.size() < dimension || (long)B.size() < dimension) {
        throw Fail("Expected at least " + to_string(dimension) +
                   " values in each RSEAS vector; got " + to_string(A.size()) +
                   " and " + to_string(B.size()));
    }
    if (!std::isfinite(error_range) || error_range < 0.0) {
        throw Fail("RSEAS error range must be a finite nonnegative number");
    }
    bool bad_weight = (long)weights.size() != dimension;
    for (double w : weights) bad_weight = bad_weight || !std::isfinite(w) || w <= 0.0;
    if (bad_weight) throw Fail("RSEAS requires " + to_string(dimension) + " positive finite weights");

    vector<double> distances(dimension);
    for (long i = 0; i < dimension; ++i) distances[i] = fabs(A[i] - B[i]);
    double maximum_distance = distances[0];  // Python max(): first maximum
    for (long i = 1; i < dimension; ++i) {
        if (distances[i] > maximum_distance) maximum_distance = distances[i];
    }
    bool outside = false;
    for (double d : distances) outside = outside || d > error_range;
    double result;
    if (outside) {
        vector<double> terms(dimension);
        for (long i = 0; i < dimension; ++i) {
            const double excess = distances[i] - error_range;
            const double clipped = excess > 0.0 ? excess : 0.0;  // max(0.0, x)
            terms[i] = weights[i] * pow(clipped, 2.0);
        }
        result = py_sum(terms);
    } else {
        result = maximum_distance - error_range;
    }
    cout << g17(result) << '\n';
}

// rmse A B DIM: sqrt(sum_i (A_i-B_i)^2).
void rmse(const vector<string>& a) {
    if (a.size() != 3) throw Fail("usage: rmse A B DIM");
    const long dimension = parse_long(a[2]);
    const vector<double> A = floats_of(a[0]), B = floats_of(a[1]);
    if ((long)A.size() < dimension || (long)B.size() < dimension) {
        throw Fail("Expected at least " + to_string(dimension) +
                   " values in each RMSE vector; got " + to_string(A.size()) +
                   " and " + to_string(B.size()));
    }
    vector<double> terms(dimension);
    for (long i = 0; i < dimension; ++i) terms[i] = pow(A[i] - B[i], 2.0);
    cout << g17(sqrt(py_sum(terms))) << '\n';
}

// errsum CURRENT TARGET LOG_FLOOR DIM ID,ID,...:
// worst_index worst_graphlet_id max_log_error 0.75*max_log_error
void errsum(const vector<string>& a) {
    if (a.size() != 5) throw Fail("usage: errsum CURRENT TARGET LOG_FLOOR DIM IDS");
    const double log_floor = parse_double(a[2]);
    const long dimension = parse_long(a[3]);
    vector<long> ids;
    {
        stringstream list(a[4]);
        string item;
        while (getline(list, item, ',')) {
            if (!item.empty()) ids.push_back(parse_long(item));
        }
    }
    const vector<double> current = floats_of(a[0]), target = floats_of(a[1]);
    if ((long)current.size() != dimension || (long)target.size() != dimension) {
        throw Fail("Expected exactly " + to_string(dimension) +
                   " graphlet frequencies; got " + to_string(current.size()) +
                   " and " + to_string(target.size()));
    }
    if ((long)ids.size() != dimension) throw Fail("Internal graphlet-ID list has the wrong length");
    vector<double> distances(dimension);
    for (long i = 0; i < dimension; ++i) {
        distances[i] = fabs(safe_log(current[i], log_floor) - safe_log(target[i], log_floor));
    }
    long worst = 0;  // max(range, key=...): first index with the largest key
    for (long i = 1; i < dimension; ++i) {
        if (distances[i] > distances[worst]) worst = i;
    }
    const double maximum_distance = distances[worst];
    cout << worst << ' ' << ids[worst] << ' ' << g17(maximum_distance) << ' '
         << g17(0.75 * maximum_distance) << '\n';
}

// eigen FILE LABEL: validate and echo the single value evs wrote.
void eigen(const vector<string>& a) {
    if (a.size() != 2) throw Fail("usage: eigen FILE LABEL");
    const vector<string> values = tokens_of(a[0]);
    if (values.size() != 1) {
        throw Fail(a[1] + " eigenvalue output must contain exactly one value; found " +
                   to_string(values.size()) + " in " + a[0]);
    }
    double value;
    try {
        value = parse_double(values[0]);
    } catch (const Fail& error) {
        throw Fail("Invalid " + a[1] + " eigenvalue '" + values[0] + "': " + error.what());
    }
    if (!std::isfinite(value)) throw Fail(a[1] + " eigenvalue must be finite, got " + g17(value));
    cout << g17(value) << '\n';
}

// gate TARGET_EV CURRENT_EV AFTER_EV EVB:
// status|after_log_distance|current_log_distance|near_target_limit|reason
void gate(const vector<string>& a) {
    if (a.size() != 4) throw Fail("usage: gate TARGET CURRENT AFTER EVB");
    const double target_ev = parse_double(a[0]), current_ev = parse_double(a[1]);
    const double after_ev = parse_double(a[2]), evb = parse_double(a[3]);
    for (double v : {target_ev, current_ev, after_ev, evb}) {
        if (!std::isfinite(v)) throw Fail("Eigenvalue gate received a non-finite value");
    }
    if (target_ev <= 0.0) throw Fail("Target largest eigenvalue must be positive, got " + g17(target_ev));
    if (current_ev <= 0.0) throw Fail("Current largest eigenvalue must be positive, got " + g17(current_ev));
    if (evb < 0.0) throw Fail("evb must be nonnegative, got " + g17(evb));

    const double after_abs = fabs(after_ev);
    const double current_distance = fabs(log(target_ev) - log(current_ev));
    const double near_target_limit = 0.002 * evb;
    if (after_abs <= 0.0) {
        cout << "DISALLOWED|inf|" << g17(current_distance) << '|' << g17(near_target_limit)
             << "|nonpositive_after_ev\n";
        return;
    }
    const double after_distance = fabs(log(target_ev) - log(after_abs));
    const char* status;
    const char* reason;
    if (after_distance < near_target_limit) {
        status = "ALLOWED";
        reason = "within_0.2_evb";  // label kept from the original script
    } else if (after_distance < current_distance) {
        status = "ALLOWED";
        reason = "closer_than_current";
    } else {
        status = "DISALLOWED";
        reason = "too_far_and_not_closer";
    }
    cout << status << '|' << g17(after_distance) << '|' << g17(current_distance) << '|'
         << g17(near_target_limit) << '|' << reason << '\n';
}

}  // namespace

int main(int argc, char* argv[]) {
    if (argc < 2) {
        cerr << "usage: " << argv[0] << " displ|rseas|rmse|errsum|eigen|gate ARGS...\n";
        return 2;
    }
    const string command = argv[1];
    const vector<string> args(argv + 2, argv + argc);
    try {
        if (command == "displ") displ(args);
        else if (command == "rseas") rseas(args);
        else if (command == "rmse") rmse(args);
        else if (command == "errsum") errsum(args);
        else if (command == "eigen") eigen(args);
        else if (command == "gate") gate(args);
        else throw Fail("unknown command '" + command + "'");
    } catch (const exception& error) {
        cerr << error.what() << '\n';
        return 1;
    }
    cout.flush();
    return cout ? 0 : 1;
}
