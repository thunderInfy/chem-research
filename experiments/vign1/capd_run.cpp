// Runs CAPD::DynSys (https://github.com/CAPDGroup/CAPD) on the vector field that capd_export.py writes. Our code, none of theirs.
//
//   bash capd_build.sh driver DIR double|mp MODEL.h OUT
//   run eval  BITS STATES               the field at each line of STATES (hex doubles), one interval per component
//   run cross BITS ORDER [NAME=VALUE]   first crossing of T = target: a logged run step by step, then CAPD's Poincare map
//
// BITS is read only by the build with -DMULTI. Settings of `cross`, with what holds without them:
//   target=T0+400 (in the first variable of the header: 400 if that is T - T0)  budget=3600 (CPU s of the whole process)  widest=10 (K, the run stops when the enclosure of T is wider)
//   abs= rel= smallest=  CAPD's tolerances and smallest step (2^-20 s), its own defaults      terms=1  of its step control
//   (CAPD goes on with the smallest step when its control asks for a smaller one; the logged run stops there)
//   set=rect2|pped2|intv2|triple|horect2|hotriple  the set type, C0Rect2Set by default; set=fixed2|norm2|hofixed2|honorm2  the same
//   doubleton (or its higher-order form) with the columns of the frame in another order, see below       factor=20  of its reorganization
//   log=1  every so many steps a line            widths=0  every so many steps the widths of all variables
//   frame=0  every so many steps how the set is stored (doubletons only), see `frame` below
//   until=  a time (2^-20 s) or steps=  a number of steps at which to stop; from=FILE  start at the state in its first line
//   once=0  with 1 the Poincare map starts from the set of the logged run just before the crossing instead of from the start
//
// A line of the log: step number, time and step length in 2^-20 s, CPU s, lower end and width of T in K, the largest relative width
// (width over middle, with its species) and the largest width in units of the sizes of the header.
#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <sys/resource.h>
#include <unistd.h>
#include "capd/capdlib.h"
#include "capd/dynset/C0DoubletonSet.hpp"
#include "capd/dynset/C0HOSet.hpp"
#ifdef MULTI
#include "capd/mpcapdlib.h"
#include "capd/dynsys/MpStepControl.h"
#include "capd/dynsys/OdeSolver.hpp"
#include "capd/poincare/TimeMap.hpp"
#include "capd/poincare/PoincareMap.hpp"
#endif
#include MODEL

// CAPD's QR policy sorts the columns by their length times the width along them, anew at every step. Two others, both with CAPD's own
// Gram-Schmidt: the columns stay in their order (weights that fall by 16 from one to the next), or they are sorted by length alone.
template <bool by_length>
struct OtherOrder : public capd::dynset::DefaultPolicy {
  template <class V, class M>
  void computeBinvB(M& B, M& inverse, const V& v) const {
    V weights(v.dimension());
    for (int i = 0; i < int(v.dimension()); ++i) weights[i] = typename M::ScalarType(by_length ? 1. : std::ldexp(1., 4 * (int(v.dimension()) - i)));
    capd::vectalg::mid(B, B);
    capd::matrixAlgorithms::orthonormalize(B, weights);
    inverse = capd::matrixAlgorithms::krawczykInverse(B);
  }
  std::string toString() const { return "OtherOrder"; }
};

#ifdef MULTI
typedef capd::MpInterval Number;
typedef capd::MpIVector Vector;
typedef capd::MpIMap Map;
typedef capd::MpC0Rect2Set Rect2;
typedef capd::MpICoordinateSection Section;
typedef capd::dynsys::OdeSolver<capd::MpIMap, capd::dynsys::MpLastTermsStepControl> Solver;
typedef capd::poincare::PoincareMap<Solver> Crossing;
const int digits = 45;
#else
typedef capd::interval Number;
typedef capd::IVector Vector;
typedef capd::IMap Map;
typedef capd::C0Rect2Set Rect2;
typedef capd::ICoordinateSection Section;
typedef capd::IOdeSolver Solver;
typedef capd::IPoincareMap Crossing;
const int digits = 17;
#endif

void out_of_time(int) {
  const char text[] = "\nLIMIT cpu budget\n";
  if (write(1, text, sizeof text - 1)) {}
  _exit(3);
}

double cpu() { return double(std::clock()) / CLOCKS_PER_SEC; }

void show(const Vector& v) {
  for (int i = 0; i < model::dimension; ++i) std::cout << " [" << v[i].leftBound() << ", " << v[i].rightBound() << "]";
}

struct Options : std::map<std::string, std::string> {
  std::string text(const std::string& name, const std::string& otherwise) const { return count(name) ? at(name) : otherwise; }
  double value(const std::string& name, double otherwise) const { return count(name) ? std::strtod(at(name).c_str(), nullptr) : otherwise; }
};

double width(const Number& v) { return toDouble((v.rightBound() - v.leftBound())); }

void widths(const Vector& v) {
  std::cout << std::setprecision(3) << "widths";
  for (int i = 0; i < model::dimension; ++i) std::cout << " " << width(v[i]);
  std::cout << "\nstate";
  for (int i = 0; i < model::dimension; ++i) std::cout << " " << toDouble(v[i].leftBound());
  std::cout << std::setprecision(digits) << std::endl;
}

void line(const Vector& v, long steps, double time, double length, double seconds) {
  int relative = 0, absolute = 1;
  double r = 0, a = 0;
  for (int i = 0; i < model::dimension; ++i) {
    const double middle = std::fabs(toDouble(v[i].leftBound()) + toDouble(v[i].rightBound())) / 2 + (i ? 0 : model::origin), w = width(v[i]);
    if (w > r * middle) r = w / middle, relative = i;
    if (i && w > a) a = w, absolute = i;
  }
  std::cout << std::setprecision(10) << "step " << steps << " t " << time << " h " << std::setprecision(4) << length << " cpu " << seconds
            << std::setprecision(10) << " T " << toDouble((model::origin + v[0]).leftBound()) << std::setprecision(3) << " width " << width(v[0]) << " relative "
            << r << " " << model::names[relative] << " absolute " << a << " " << model::names[absolute] << std::setprecision(digits) << std::endl;
}

// The set is x + C r0 + B r. Printed: identity 1 if B is the unit matrix (CAPD's policy falls back to it without a word when Gram-Schmidt
// throws), the widest entry of B, how far B^-1 B is from the unit matrix, and for T and the widest species the widths of C r0 and of B r.
template <class Set>
auto frame(const Set& set, int) -> decltype(set.get_B(), set.get_C(), set.get_r0(), void()) {
  const int n = model::dimension;
  const auto B = set.get_B();
  const auto unit = set.get_invB() * B;
  bool identity = true;
  double thick = 0, off = 0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      const double low = toDouble(B[i][j].leftBound()), high = toDouble(B[i][j].rightBound()), one = i == j;
      if (low != one || high != one) identity = false;
      thick = std::max(thick, high - low);
      off = std::max(off, std::max(std::fabs(toDouble(unit[i][j].leftBound()) - one), std::fabs(toDouble(unit[i][j].rightBound()) - one)));
    }
  const Vector first = set.get_C() * set.get_r0(), second = B * set.get_r();
  int widest = 1;
  for (int i = 1; i < n; ++i)
    if (width(first[i]) + width(second[i]) > width(first[widest]) + width(second[widest])) widest = i;
  std::cout << std::setprecision(3) << "frame identity " << identity << " thick " << thick << " off " << off << " T " << width(first[0]) << " + "
            << width(second[0]) << " " << model::names[widest] << " " << width(first[widest]) << " + " << width(second[widest])
            << std::setprecision(digits) << std::endl;
}

template <class Set>
void frame(const Set&, long) {}

template <class Set>
int cross(Map& field, int order, const Options& options) {
  const long budget = long(options.value("budget", 3600)), log = long(options.value("log", 1)), all = long(options.value("widths", 0)), stored = long(options.value("frame", 0));
  const double target = options.value("target", model::target), widest = options.value("widest", 10), until = options.value("until", 1e300);
  const double most = options.value("steps", 1e300), smallest = options.value("smallest", 1. / 1048576.);
  const bool once = options.value("once", 0) != 0;
  rlimit limit = {rlim_t(budget), rlim_t(budget + 60)};
  setrlimit(RLIMIT_CPU, &limit);
  std::signal(SIGXCPU, out_of_time);
  Vector start(model::dimension);
  start[0] = Number(model::start_temperature);
  if (options.count("from")) {
    std::ifstream file(options.at("from"));
    std::string word;
    for (int i = 0; i < model::dimension; ++i) file >> word, start[i] = Number(std::strtod(word.c_str(), nullptr));
  }
  Solver solver(field, order, typename Solver::StepControlType(int(options.value("terms", 1)), smallest));
  if (options.count("abs")) solver.setAbsoluteTolerance(options.value("abs", 0));
  if (options.count("rel")) solver.setRelativeTolerance(options.value("rel", 0));
  std::cout << "tolerances " << solver.getAbsoluteTolerance() << " " << solver.getRelativeTolerance() << " order " << order << " target "
            << target << " budget " << budget;
  for (const auto& option : options) std::cout << " " << option.first << "=" << option.second;
  std::cout << std::endl;
  Set set(start);
  if (options.count("factor")) set.setC0Factor(options.value("factor", 20));
  for (int logged = 1; logged >= 0; --logged) {
    const double began = cpu();
    long steps = 0;
    double time = 0, length = 0;
    Vector now = start;
    try {
      if (logged) {
        solver.getStepControl().init(solver, set.getCurrentTime(), set);
        double before = toDouble(now[0].rightBound());
        while (!(now[0].leftBound() > target)) {
          const bool wide = !(width(now[0]) <= widest), small = steps && length <= smallest;
          if (cpu() > budget - 5 || time >= until || steps >= most || wide || small) {
            std::cout << (wide ? "STOP width of T" : small ? "STOP smallest step" : cpu() > budget - 5 ? "LIMIT cpu budget" : "END as asked") << std::endl;
            line(now, steps, time, length, cpu() - began);
            widths(now);
            return 3;
          }
          const double upper = toDouble(now[0].rightBound());
          if (once && upper + 3 * std::fabs(upper - before) > target) break;
          before = upper;
          set.move(solver);
          ++steps;
          now = Vector(set);
          time = toDouble(set.getCurrentTime().rightBound());
          length = toDouble(solver.getStep().rightBound());
          if (steps % log == 0) line(now, steps, time, length, cpu() - began);
          if (all && steps % all == 0) widths(now);
          if (stored && steps % stored == 0) frame(set, 0);
        }
        line(now, steps, time, length, cpu() - began);
        std::cout << (once ? "BEFORE" : "PASSED");
        show(now);
        std::cout << std::endl;
      } else {
        if (!once) {
          set = Set(start);
          if (options.count("factor")) set.setC0Factor(options.value("factor", 20));
        }
        Section section(model::dimension, 0, Number(target));
        Crossing crossing(solver, section, capd::poincare::MinusPlus);
        Number when;
        const Vector there = crossing(set, when);
        std::cout << "CROSSING time/2^-20 s [" << when.leftBound() << ", " << when.rightBound() << "] state";
        show(there);
        std::cout << std::endl;
      }
    } catch (std::exception& e) {
      std::cout << "EXCEPTION after " << steps << " logged steps: " << e.what() << std::endl;
      line(now, steps, time, length, cpu() - began);
      widths(now);
      if (once) return 4;
    }
    std::cout << (logged ? "logged run" : "Poincare map") << " cpu " << cpu() - began << std::endl;
  }
  return 0;
}

int main(int argc, char** argv) {
  if (argc < 4) return 2;
#ifdef MULTI
  capd::MpFloat::setDefaultPrecision(std::atoi(argv[2]));
#endif
  std::cout << std::setprecision(digits);
  Map field(model::field<capd::autodiff::Node>, model::dimension, model::dimension, model::count);
  const std::vector<Number> p = model::parameters<Number>();
  for (int i = 0; i < model::count; ++i) field.setParameter(i, p[i]);

  if (std::string(argv[1]) == "eval") {
    std::ifstream file(argv[3]);
    for (std::string line; std::getline(file, line);) {
      std::istringstream words(line);
      Vector x(model::dimension);
      std::string word;
      for (int i = 0; i < model::dimension; ++i) words >> word, x[i] = Number(std::strtod(word.c_str(), nullptr));
      show(field(x));
      std::cout << "\n";
    }
    return 0;
  }

  Options options;
  for (int i = 4; i < argc; ++i) {
    const std::string word = argv[i];
    options[word.substr(0, word.find('='))] = word.substr(word.find('=') + 1);
  }
  const std::string type = options.text("set", "rect2");
  const int order = std::atoi(argv[3]);
  if (type == "rect2") return cross<Rect2>(field, order, options);
#ifndef MULTI
  if (type == "pped2") return cross<capd::C0Pped2Set>(field, order, options);
  if (type == "intv2") return cross<capd::C0Intv2Set>(field, order, options);
  if (type == "triple") return cross<capd::C0TripletonSet>(field, order, options);
  if (type == "horect2") return cross<capd::C0HORect2Set>(field, order, options);
  typedef capd::dynset::C0DoubletonSet<capd::IMatrix, capd::dynset::FactorReorganization<OtherOrder<false>>> Fixed2;
  typedef capd::dynset::C0DoubletonSet<capd::IMatrix, capd::dynset::FactorReorganization<OtherOrder<true>>> Norm2;
  if (type == "fixed2") return cross<Fixed2>(field, order, options);
  if (type == "norm2") return cross<Norm2>(field, order, options);
  if (type == "hofixed2") return cross<capd::dynset::C0HOSet<Fixed2>>(field, order, options);
  if (type == "honorm2") return cross<capd::dynset::C0HOSet<Norm2>>(field, order, options);
  if (type == "hotriple") return cross<capd::C0HOTripletonSet>(field, order, options);
#endif
  return 2;
}
