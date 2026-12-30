// Runs CAPD::DynSys (https://github.com/CAPDGroup/CAPD) on the vector field that capd_export.py writes. Our code, none of theirs.
//
//   g++ -O2 -std=c++17 -frounding-math [-DMULTI] -DMODEL='"model.h"' capd_run.cpp `capd-config --cflags --libs` -o run
//   run eval  BITS STATES          the field at each line of STATES (hex doubles), one interval per component
//   run cross BITS ORDER [TARGET]  first crossing of T = TARGET: a logged run step by step, then CAPD's Poincare map
//
// BITS is read only by the build with -DMULTI. Everything in `cross` that is not named in the note is CAPD's default.
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <sys/resource.h>
#include <unistd.h>
#include "capd/capdlib.h"
#ifdef MULTI
#include "capd/mpcapdlib.h"
#include "capd/dynsys/MpStepControl.h"
#include "capd/dynsys/OdeSolver.hpp"
#include "capd/poincare/TimeMap.hpp"
#include "capd/poincare/PoincareMap.hpp"
#endif
#include MODEL

#ifdef MULTI
typedef capd::MpInterval Number;
typedef capd::MpIVector Vector;
typedef capd::MpIMap Map;
typedef capd::MpC0Rect2Set Set;
typedef capd::MpICoordinateSection Section;
typedef capd::dynsys::OdeSolver<capd::MpIMap, capd::dynsys::MpLastTermsStepControl> Solver;
typedef capd::poincare::PoincareMap<Solver> Crossing;
const int digits = 45;
#else
typedef capd::interval Number;
typedef capd::IVector Vector;
typedef capd::IMap Map;
typedef capd::C0Rect2Set Set;
typedef capd::ICoordinateSection Section;
typedef capd::IOdeSolver Solver;
typedef capd::IPoincareMap Crossing;
const int digits = 17;
#endif

const long budget = 3600;  // CPU seconds of the whole process

void out_of_time(int) {
  const char text[] = "\nLIMIT cpu budget\n";
  if (write(1, text, sizeof text - 1)) {}
  _exit(3);
}

double cpu() { return double(std::clock()) / CLOCKS_PER_SEC; }

void show(const Vector& v) {
  for (int i = 0; i < model::dimension; ++i) std::cout << " [" << v[i].leftBound() << ", " << v[i].rightBound() << "]";
}

int main(int argc, char** argv) {
  if (argc < 4) return 2;
  rlimit limit = {budget, budget + 60};
  setrlimit(RLIMIT_CPU, &limit);
  std::signal(SIGXCPU, out_of_time);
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

  const int order = std::atoi(argv[3]);
  const double target = argc > 4 ? std::atof(argv[4]) : model::target;
  Vector start(model::dimension);
  start[0] = Number(model::start_temperature);
  for (int logged = 1; logged >= 0; --logged) {
    const double began = cpu();
    Solver solver(field, order);
    Set set(start);
    long steps = 0;
    try {
      if (logged) {
        std::cout << "tolerances " << solver.getAbsoluteTolerance() << " " << solver.getRelativeTolerance() << " order " << order
                  << " target " << target << "\n";
        solver.getStepControl().init(solver, set.getCurrentTime(), set);
        for (Vector now = start; !(now[0].leftBound() > target); now = Vector(set)) {
          set.move(solver);
          ++steps;
          const Vector then(set);
          std::cout << std::setprecision(10) << "step " << steps << " t " << set.getCurrentTime().rightBound() << " h "
                    << solver.getStep().rightBound() << " cpu " << cpu() - began << " T " << then[0].leftBound() << std::setprecision(3)
                    << " width";
          for (int i = 0; i < model::dimension; ++i) std::cout << " " << (then[i].rightBound() - then[i].leftBound());
          std::cout << std::setprecision(digits) << std::endl;
        }
        std::cout << "PASSED";
        show(Vector(set));
        std::cout << std::endl;
      } else {
        Section section(model::dimension, 0, Number(target));
        Crossing crossing(solver, section, capd::poincare::MinusPlus);
        Number time;
        const Vector there = crossing(set, time);
        std::cout << "CROSSING time/2^-20 s [" << time.leftBound() << ", " << time.rightBound() << "] state";
        show(there);
        std::cout << std::endl;
      }
    } catch (std::exception& e) {
      std::cout << "EXCEPTION after " << steps << " logged steps: " << e.what() << std::endl;
    }
    std::cout << (logged ? "logged run" : "Poincare map") << " cpu " << cpu() - began << std::endl;
  }
}
