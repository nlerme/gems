// SPDX-License-Identifier: MIT
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include "mex.h"
#include <gems/gems.hpp>
#include "native_costs.hpp"
#include <memory>
#include <cstring>

namespace {
using namespace gems;
using Array = const mxArray*;
using Owner = std::unique_ptr<mxArray, decltype(&mxDestroyArray)>;
// Adopt one mxArray pointer and release it on scope exit.
Owner own(mxArray* p) {
    return Owner(p, mxDestroyArray);
}
// Return a borrowed struct field or nullptr for an absent or empty field.
Array field(Array s, const char* key) {
    auto a = mxGetField(s, 0, key);
    return a && !mxIsEmpty(a) ? a : nullptr;
}
// Reject nonscalar structs and names outside the supplied set.
void fields(Array s, std::initializer_list<std::string> valid) {
    require(mxIsStruct(s) && mxGetNumberOfElements(s) == 1, "Expected a scalar struct");
    for (int i = 0; i < mxGetNumberOfFields(s); i++) {
        std::string k = mxGetFieldNameByNumber(s, i);
        if (std::find(valid.begin(), valid.end(), k) == valid.end())
            throw std::invalid_argument("Unknown field: " + k);
    }
}
// Copy one MATLAB character row into a C++ string.
std::string str(Array a) {
    require(a && mxIsChar(a) && mxGetM(a) == 1, "Use a character row for names");
    auto raw = mxArrayToString(a);
    require(raw, "Cannot read name");
    std::string t(raw);
    mxFree(raw);
    return t;
}
// Read an optional text field with a default value.
std::string option(Array s, const char* key, const char* fallback) {
    auto a = field(s, key);
    return a ? str(a) : fallback;
}
// Require a real full numeric or logical array.
void numeric(Array a) {
    require(a && (mxIsNumeric(a) || mxIsLogical(a)) && !mxIsComplex(a) && !mxIsSparse(a),
            "Expected a real, full numeric array");
}
// Cache array metadata once. No MATLAB API calls in dense factor lookups.
struct View {
    const void* data;
    mxClassID type;
    View(Array a) : data(mxGetData(a)), type(mxGetClassID(a)) {}
};
// Read element i as an accumulator value, checking integer precision.
template <class T> Real read(View a, std::size_t i) {
    auto v = static_cast<const T*>(a.data)[i];
    if (std::is_integral<T>::value && sizeof(T) >= 8) {
        if (std::abs(Real(v)) >= std::ldexp(Real(1), std::numeric_limits<Real>::digits))
            throw std::overflow_error("Integer exceeds accumulator precision");
    }
    return checked(Real(v));
}
// Dispatch a valid zero-based linear index by MATLAB storage class.
Real at(View a, std::size_t i) {
    switch (a.type) {
    case mxDOUBLE_CLASS:
        return read<double>(a, i);
    case mxSINGLE_CLASS:
        return read<float>(a, i);
    case mxINT8_CLASS:
        return read<int8_T>(a, i);
    case mxUINT8_CLASS:
        return read<uint8_T>(a, i);
    case mxINT16_CLASS:
        return read<int16_T>(a, i);
    case mxUINT16_CLASS:
        return read<uint16_T>(a, i);
    case mxINT32_CLASS:
        return read<int32_T>(a, i);
    case mxUINT32_CLASS:
        return read<uint32_T>(a, i);
    case mxINT64_CLASS:
        return read<int64_T>(a, i);
    case mxUINT64_CLASS:
        return read<uint64_T>(a, i);
    case mxLOGICAL_CLASS:
        return read<mxLogical>(a, i);
    default:
        throw std::invalid_argument("Invalid numeric type");
    }
}
// Read one signed integer option or return its default.
int scalar(Array s, const char* name, int fallback) {
    Array a = field(s, name);
    if (!a)
        return fallback;
    numeric(a);
    require(mxGetNumberOfElements(a) == 1, "Expected an integer scalar");
    return number<int>(at(a, 0));
}
// Convert N labels in 1:L to zero-based indices. An absent vector stays empty.
Labels labels(Array a, int n, int L) {
    if (!a)
        return {};
    numeric(a);
    require(mxGetNumberOfElements(a) == std::size_t(n), "Expected N labels");
    Labels u(n);
    View values(a);
    for (int p = 0; p < n; p++) {
        int x = number<int>(at(values, p));
        require(x >= 1 && x <= L, "MATLAB labels must be in 1:L");
        u[p] = x - 1;
    }
    return u;
}
// Return a newly allocated N-by-1 double vector with one-based labels.
mxArray* export_labels(const Labels& u) {
    auto a = mxCreateDoubleMatrix(u.size(), 1, mxREAL);
    double* data = mxGetPr(a);
    for (std::size_t p = 0; p < u.size(); p++)
        data[p] = u[p] + 1;
    return a;
}
// Convert a numeric M-by-K array of sites in 1:N into zero-based tuples.
template <std::size_t K> auto sites(Array a, int n) {
    std::vector<std::array<int, K>> rows;
    if (!a)
        return rows;
    numeric(a);
    require(mxGetNumberOfDimensions(a) == 2 && mxGetN(a) == K, "Use one row per factor");
    int count = index_of_size(mxGetM(a));
    rows.resize(count);
    View values(a);
    for (int i = 0; i < count; i++)
        for (std::size_t j = 0; j < K; j++) {
            int p = number<int>(at(values, i + j * count));
            require(p > 0 && p <= n, "Site outside 1:N");
            rows[i][j] = p - 1;
        }
    return rows;
}
// Evaluate a handle with temporary arguments and own its single result.
Owner call(Array fn, std::initializer_list<mxArray*> values) {
    std::vector<mxArray*> args{const_cast<mxArray*>(fn)};
    args.insert(args.end(), values.begin(), values.end());
    mxArray* result = nullptr;
    auto err = own(mexCallMATLABWithTrap(1, &result, int(args.size()), args.data(), "feval"));
    for (auto a : values)
        mxDestroyArray(a);
    auto out = own(result);
    if (err || !out)
        throw std::runtime_error("MATLAB callback failed. Check its signature and output.");
    return out;
}
// Map zero-based cost arguments to MATLAB indices and require one finite scalar.
Real callback(Array fn, std::initializer_list<int> args) {
    auto it = args.begin();
    auto arg = [&](int i) { return mxCreateDoubleScalar(double(it[i]) + 1); };
    auto v = args.size() == 2   ? call(fn, {arg(0), arg(1)})
             : args.size() == 3 ? call(fn, {arg(0), arg(1), arg(2)})
                                : call(fn, {arg(0), arg(1), arg(2), arg(3)});
    numeric(v.get());
    require(mxGetNumberOfElements(v.get()) == 1, "Cost callback must return one scalar");
    return at(v.get(), 0);
}
// Check K label axes of extent L. Return zero for shared tables or L^K per factor.
std::size_t stride(Array a, int k, int L, std::size_t count) {
    numeric(a);
    std::size_t page = 1;
    const auto nd = mxGetNumberOfDimensions(a);
    const auto dims = mxGetDimensions(a);
    for (int j = 0; j < k; j++) {
        require((j < int(nd) ? dims[j] : 1) == std::size_t(L),
                "Expected L along each label dimension");
        require(page <= SIZE_MAX / std::size_t(L), "Table too large");
        page *= L;
    }
    const auto total = mxGetNumberOfElements(a);
    require(nd <= std::size_t(k + 1) &&
                (total == page || (total % page == 0 && total / page == count)),
            "Wrong number of cost tables");
    return total == page ? 0 : page;
}
// Create a typed pair evaluator from a table, handle or registered name.
template <class C> typename Energy<C>::Pair pair_cost(Array a, int L, std::size_t count) {
    if (!a)
        return {};
    if (mxIsClass(a, "function_handle"))
        return [a](int i, int x, int y) { return number<C>(callback(a, {i, x, y})); };
    if (mxIsChar(a)) {
        auto p = gems_native::PairCost(str(a));
        return [p](int i, int x, int y) { return number<C>(p(i, x, y)); };
    }
    auto s = stride(a, 2, L, count);
    View values(a);
    return
        [=](int i, int x, int y) { return number<C>(at(values, s * i + x + std::size_t(L) * y)); };
}
// Create an energy of capacity type C borrowing validated MATLAB inputs for this call.
template <class C> Energy<C> model(Array s) {
    int n = scalar(s, "n", 0), L = scalar(s, "labels", 0);
    Energy<C> e(n, L);
    if (auto a = field(s, "unary")) {
        if (mxIsClass(a, "function_handle"))
            e.unary = [a](int p, int x) { return number<C>(callback(a, {p, x})); };
        else if (mxIsChar(a)) {
            auto fn = gems_native::UnaryCost(str(a));
            e.unary = [fn](int p, int x) { return number<C>(fn(p, x)); };
        } else {
            auto pitch = stride(a, 1, L, n);
            e.unary = [values = View(a), pitch](int p, int x) {
                return number<C>(at(values, pitch * p + x));
            };
        }
    }
    e.pairs = sites<2>(field(s, "pairs"), n);
    e.triples = sites<3>(field(s, "triples"), n);
    auto v = field(s, "pairwise"), t = field(s, "ternary");
    require(!v || !e.pairs.empty(), "Pair costs need pairs");
    require(!t || !e.triples.empty(), "Ternary costs need triples");
    e.pairwise = pair_cost<C>(v, L, e.pairs.size());
    e.majorant = pair_cost<C>(field(s, "majorant"), L, e.pairs.size());
    if (t) {
        if (mxIsClass(t, "function_handle"))
            e.ternary = [t](int i, int x, int y, int z) {
                return number<C>(callback(t, {i, x, y, z}));
            };
        else if (mxIsChar(t)) {
            auto fn = gems_native::TripleCost(str(t));
            e.ternary = [fn](int i, int x, int y, int z) { return number<C>(fn(i, x, y, z)); };
        } else {
            auto pitch = stride(t, 3, L, e.triples.size());
            View values(t);
            e.ternary = [=](int i, int x, int y, int z) {
                return number<C>(
                    at(values, pitch * i + x + std::size_t(L) * (y + std::size_t(L) * z)));
            };
        }
    }
    return e;
}
// Read a numeric vector of at least two positive extents in MATLAB axis order.
Labels shape(Array a) {
    numeric(a);
    int nd = index_of_size(mxGetNumberOfElements(a));
    require(nd >= 2 && mxGetNumberOfDimensions(a) == 2 && (mxGetM(a) == 1 || mxGetN(a) == 1),
            "Use a vector with at least two grid dimensions");
    Labels dims(nd);
    for (int i = 0; i < nd; ++i) {
        dims[i] = number<int>(at(a, i));
        require(dims[i] > 0, "Grid dimensions must be positive");
    }
    return dims;
}

// Return M-by-2 int32 site pairs directly in the MATLAB output buffer.
mxArray* grid_pairs(Array dimensions, Array level) {
    numeric(level);
    require(mxGetNumberOfElements(level) == 1, "Connectivity must be an integer scalar");
    GridShape grid(shape(dimensions), number<int>(at(level, 0)));
    int m = grid.pair_count();
    auto result = mxCreateNumericMatrix(m, 2, mxINT32_CLASS, mxREAL);
    auto data = static_cast<int32_T*>(mxGetData(result));
    int row = 0;
    grid.for_each_pair([&](int p, int q) {
        data[row] = p + 1;
        data[std::size_t(m) + row++] = q + 1;
    });
    return result;
}

// Parse the scalar options struct for N sites and L labels, including custom domains.
Options options(Array s, int n, int L) {
    Options o;
    o.flow.engine = engine(option(s, "engine", "mbk"));
    o.move = move_type(option(s, "move", "expansion"));
    o.flow.threads = scalar(s, "threads", 1);
    o.flow.blocks = scalar(s, "blocks", 16);
    o.flow.connectivity = scalar(s, "connectivity", 0);
    require(o.flow.connectivity >= 0, "Connectivity must be nonnegative");
    if (auto a = field(s, "shape")) {
        o.flow.shape = shape(a);
        require(GridShape(o.flow.shape, o.flow.connectivity).sites() == n,
                "Grid dimensions must match sites");
    }
    o.width = scalar(s, "width", 2);
    o.padding = scalar(s, "padding", 1);
    o.jump = scalar(s, "jump", 0);
    o.steps = scalar(s, "steps", 1);
    o.max_cycles = scalar(s, "maxCycles", 0);
    int seed = scalar(s, "seed", 120);
    require(seed >= 0, "Negative seed");
    o.seed = unsigned(seed);
    auto order = option(s, "order", "forward");
    if (order == "backward")
        o.order = Order::Backward;
    else if (order == "shuffle")
        o.order = Order::Shuffle;
    else
        require(order == "forward", "Unknown move order");
    o.initial = labels(field(s, "initial"), n, L);
    o.proposal = labels(field(s, "proposal"), n, L);
    if (auto fn = field(s, "custom")) {
        require(mxIsClass(fn, "function_handle") && o.move == Move::Custom,
                "Use move custom and a function handle");
        o.custom = [fn, n, L](const Labels& u, int step) {
            auto a = call(fn, {export_labels(u), mxCreateDoubleScalar(step + 1)});
            Domains d(n);
            if (mxIsCell(a.get())) {
                require(mxGetNumberOfElements(a.get()) == std::size_t(n),
                        "Expected N custom domains");
                for (int p = 0; p < n; p++) {
                    auto cell = mxGetCell(a.get(), p);
                    require(cell, "Empty custom domain");
                    numeric(cell);
                    auto list = labels(cell, index_of_size(mxGetNumberOfElements(cell)), L);
                    d.data.insert(d.data.end(), list.begin(), list.end());
                    d.finish();
                }
            } else {
                auto v = labels(a.get(), n, L);
                require(!v.empty(), "Empty proposal");
                for (int p = 0; p < n; p++) {
                    if (u[p] == v[p])
                        d.add({u[p]});
                    else
                        d.add({u[p], v[p]});
                }
            }
            return d;
        };
    }
    return o;
}
// Export one or more energies as a row of int64 or double according to C.
template <class C> mxArray* energies(const std::vector<Real>& xs) {
    if (std::is_integral<C>::value) {
        auto a = mxCreateNumericMatrix(1, xs.size(), mxINT64_CLASS, mxREAL);
        auto p = static_cast<int64_T*>(mxGetData(a));
        for (std::size_t i = 0; i < xs.size(); i++)
            p[i] = number<int64_t>(xs[i]);
        return a;
    } else {
        auto a = mxCreateDoubleMatrix(1, xs.size(), mxREAL);
        for (std::size_t i = 0; i < xs.size(); i++)
            mxGetPr(a)[i] = number<double>(xs[i]);
        return a;
    }
}
// Minimize the model and populate one to three outputs: labels, energy and diagnostics.
template <class C> void solve(Array s, Array opts, int count, mxArray** out) {
    auto e = model<C>(s);
    auto o = options(opts, e.n, e.L);
    auto r = minimize(e, o);
    out[0] = export_labels(r.labels);
    if (count >= 2)
        out[1] = energies<C>({r.energy});
    if (count >= 3) {
        const char* keys[] = {"cycles",    "attempts", "accepted", "bounded",
                              "converged", "history",  "version"};
        auto info = mxCreateStructMatrix(1, 1, 7, keys);
        mxSetField(info, 0, "cycles", mxCreateDoubleScalar(r.cycles));
        mxSetField(info, 0, "attempts", mxCreateDoubleScalar(double(r.attempts)));
        mxSetField(info, 0, "accepted", mxCreateDoubleScalar(double(r.accepted)));
        mxSetField(info, 0, "bounded", mxCreateDoubleScalar(double(r.bounded)));
        mxSetField(info, 0, "converged", mxCreateLogicalScalar(r.converged));
        mxSetField(info, 0, "history", energies<C>(r.history));
        mxSetField(info, 0, "version", mxCreateString(version));
        out[2] = info;
    }
}
} // namespace
// Dispatch (model, options) to a typed solve or ('grid', shape, level) to one pair matrix.
void mexFunction(int nlhs, mxArray** plhs, int nrhs, const mxArray** prhs) {
    try {
        if (nrhs == 3 && mxIsChar(prhs[0]) && str(prhs[0]) == "grid") {
            require(nlhs == 1, "Use pairs = GEMS_Grid(shape, connectivity)");
            plhs[0] = grid_pairs(prhs[1], prhs[2]);
            return;
        }
        require(nrhs == 2 && nlhs >= 1 && nlhs <= 3, "Use [u,E,info] = GEMS(model,options)");
        auto m = prhs[0], o = prhs[1];
        fields(m, {"n", "labels", "unary", "pairs", "pairwise", "triples", "ternary", "majorant"});
        fields(o, {"engine", "move", "capacity", "threads", "blocks", "shape", "connectivity",
                   "width", "padding", "jump", "steps", "seed", "maxCycles", "order", "initial",
                   "proposal", "custom"});
        auto t = option(o, "capacity", "double");
        if (t == "int32")
            solve<int32_t>(m, o, nlhs, plhs);
        else if (t == "int64")
            solve<int64_t>(m, o, nlhs, plhs);
        else if (t == "single")
            solve<float>(m, o, nlhs, plhs);
        else if (t == "double")
            solve<double>(m, o, nlhs, plhs);
        else
            throw std::invalid_argument("Unknown capacity type");
    } catch (const std::exception& e) {
        mexErrMsgIdAndTxt("GEMS:Error", "%s", e.what());
    } catch (...) {
        mexErrMsgIdAndTxt("GEMS:Error", "Unknown native exception");
    }
}
