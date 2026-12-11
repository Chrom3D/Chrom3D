#ifndef GUARD_UTIL_H
#define GUARD_UTIL_H

#include <stdint.h>
#include <numeric>
#include <vector>
#include <string>
#include <sstream>

//#include "Bead.h"
//#include "Chromosome.h"
#include <math.h>
#include <cmath>
#include <iostream>
#include <random>
#include <numeric>
#include <algorithm>

#include <map>

#include <exception>
#include <stdexcept>
#include <limits>

#include "Coordinates.h"


typedef unsigned int uint;

typedef std::mt19937 ENG; // Same generator (and same numbers for a given seed) as boost::random::mt19937

const double PRECISIONCONST=1.0e-15;


namespace util {
  const double PI=3.14159265358979323846264338327950;

  // x*x. Used instead of pow(x,2): when optimising, Clang replaces pow(x,2) by x*x (so that is what
  // Chrom3D computed), but the pow function itself sometimes differs from x*x in the last bit, and not
  // every compiler or optimisation level makes that replacement.
  inline double square(double x) { return x * x; }

  // a*b+c, rounded as the earlier versions of Chrom3D (built with their Makefile) rounded it on this
  // type of processor: on 64-bit ARM (e.g. Apple Silicon) as one fused multiply-add (a single rounding),
  // because Clang fuses a*b+c written in one expression there; on other processors (e.g. x86-64, whose
  // basic instruction set has no fused multiply-add) as a multiplication followed by an addition.
  // The build turns off any other fusing by the compiler (-ffp-contract=off, see the Makefile), so the
  // results depend on the type of processor (as before) but not on the compiler or optimisation level.
#if defined(__aarch64__) || defined(__arm64__)
  inline double mulAdd(double a, double b, double c) { return std::fma(a, b, c); }
#else
  inline double mulAdd(double a, double b, double c) { return a * b + c; }
#endif

  // Sets s = sin(theta) and c = cos(theta) in rotatePointsAroundArbitraryAxis. On macOS, Clang (when
  // optimising) computed the two together there with the math library's __sincos_stret, which sometimes
  // differs in the last bit from separate sin() and cos() calls. It is called directly so that the result
  // does not depend on the compiler. (createSelfAvoidingWalk uses separate calls, see Util.cpp.) Other
  // systems use sin() and cos(), which compilers merge where they did before (GCC into sincos).
  inline void sinCos(double theta, double &s, double &c) {
#if defined(__APPLE__)
    struct __double2 res = __sincos_stret(theta);
    s = res.__sinval;
    c = res.__cosval;
#else
    s = sin(theta);
    c = cos(theta);
#endif
  }

  double euclideanDistance(const CoordinateVector&, const CoordinateVector&);
  CoordinateMatrix repeatVector(const CoordinateVector&, uint);
  CoordinateVector normalizeVector(const CoordinateVector&);
  CoordinateMatrix rotatePointsAroundArbitraryAxis(double, const CoordinateVector&, const CoordinateVector&, const CoordinateMatrix&);
  double unif_real(double, double, ENG&);
  int unif_int(uint, uint, ENG&);
  // Do beads at (x1,y1,z1) and (x2,y2,z2) with these radii clash? (In the header so that it can be inlined
  // in the loops that call it most.)
  inline bool coordClash(double x1, double y1, double z1, double x2, double y2, double z2, double radius1, double radius2) {
    return (square(x1-x2) + square(y1-y2) + square(z1-z2)) < square(radius1+radius2)-PRECISIONCONST;
  }
  bool coordClash(const CoordinateVector&, const CoordinateVector&, double, double);
  bool coordClash(const CoordinateVector&, const CoordinateMatrix&, uint, double, const std::vector<double>&);
  CoordinateMatrix createSelfAvoidingWalk(const std::vector<double>&, const CoordinateVector&, ENG& eng, uint maxIter=1000);
  std::vector<std::string> &split(const std::string&, char, std::vector<std::string>&);
  std::vector<std::string> split(const std::string&, char);
  std::vector<double> &splitDbl(const std::string&, char, std::vector<double>&);
  std::vector<double> splitDbl(const std::string&, char);
  std::map<std::string, std::string> makeMap(std::vector<std::string>, std::vector<std::string>);
  std::string errorLine(uint line_counter, std::string filename);

  // The functions in parse_detail read numbers in the same way as boost::lexical_cast (as in boost 1.92),
  // which earlier versions used; see parseNumber below.
  namespace parse_detail {
    // Are the n characters at s the same as word (lower-case letters), ignoring case?
    inline bool equalsIgnoringCase(const char *s, const char *word, std::size_t n) {
      for(std::size_t i=0; i!=n; i++) {
        if(s[i] != word[i] and s[i] != word[i] - 'a' + 'A') return false;
      }
      return true;
    }

    // "inf", "infinity", "nan" or "nan(...)", in any case and with an optional sign.
    template<typename T> bool readInfNan(const std::string &s, T &value) {
      const char *begin = s.data();
      const char *end = begin + s.size();
      if(begin == end) return false;
      const bool minus = (*begin == '-');
      if(minus or *begin == '+') begin++;
      if(end - begin < 3) return false;
      if(equalsIgnoringCase(begin, "nan", 3)) {
        begin += 3;
        if(begin != end and (end - begin < 2 or *begin != '(' or *(end-1) != ')')) return false;
        value = minus ? std::copysign(std::numeric_limits<T>::quiet_NaN(), T(-1)) : std::numeric_limits<T>::quiet_NaN();
        return true;
      }
      if((end - begin == 3 and equalsIgnoringCase(begin, "inf", 3)) or (end - begin == 8 and equalsIgnoringCase(begin, "infinity", 8))) {
        value = minus ? -std::numeric_limits<T>::infinity() : std::numeric_limits<T>::infinity();
        return true;
      }
      return false;
    }

    // A floating-point number: read with the C++ stream from the first to the last character (no spaces
    // skipped), except inf and nan (see above), and not if the string ends in 'e', 'E', '+' or '-'
    // (such as "1e" or "1.0e-", which some libraries accept).
    template<typename T> bool readFloat(const std::string &s, T &value) {
      if(readInfNan(s, value)) return true;
      std::istringstream iss(s);
      iss.unsetf(std::ios::skipws);
      if(not (iss >> value) or iss.get() != std::char_traits<char>::eof()) return false;
      const char last = s[s.size()-1];
      return not (last == 'e' or last == 'E' or last == '+' or last == '-');
    }

    inline bool read(const std::string &s, double &value) { return readFloat(s, value); }
    inline bool read(const std::string &s, float &value) { return readFloat(s, value); }

    // An int: an optional sign and decimal digits (nothing else), within the range of int.
    inline bool read(const std::string &s, int &value) {
      std::size_t i = 0;
      const bool minus = (i != s.size() and s[i] == '-');
      if(i != s.size() and (s[i] == '-' or s[i] == '+')) i++;
      if(i == s.size()) return false;
      const unsigned long long limit = (unsigned long long)(std::numeric_limits<int>::max()) + (minus ? 1 : 0);
      unsigned long long magnitude = 0;
      for(; i != s.size(); i++) {
        if(s[i] < '0' or s[i] > '9') return false;
        magnitude = magnitude * 10 + (unsigned long long)(s[i] - '0');
        if(magnitude > limit) return false;
      }
      value = minus ? int(-(long long)magnitude) : int(magnitude);
      return true;
    }
  }

  // Converts a whole string to a number (double, float or int), e.g. parseNumber<double>("0.2"). It
  // accepts the same strings, and gives the same values, as boost::lexical_cast, which it replaces: the
  // whole string must be the number, without spaces before or after it, so e.g. "1,0.5" and " 0.5" are
  // errors; "inf" and "nan" are accepted for double and float. Throws std::invalid_argument otherwise.
  template<typename T> T parseNumber(const std::string &s) {
    T value;
    if(not parse_detail::read(s, value)) {
      throw std::invalid_argument("Could not read '" + s + "' as a number");
    }
    return value;
  }

  class MoveException: public std::exception {
  public:
    MoveException();
    const char* what() const noexcept override {return "Unacceptable move!";}
  };

}
#endif
