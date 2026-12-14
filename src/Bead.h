#ifndef GUARD_BEAD_H
#define GUARD_BEAD_H

#include <string>
#include <iostream>
#include <math.h>
#include "Util.h"


class Bead {
 public:
  Bead(int, int, double, std::string);
  Bead();
  void setCoordinates(double, double, double);  
  void setColor(float, float, float);
  // (getX, getY, getZ, getRadius and operator- are defined below, in the header, so that they can be
  // inlined where they are used most.)
  double getX() { return x; }
  double getY() { return y; }
  double getZ() { return z; }
  double getRadius() { return radius; }
  uint getBpSpan();
  std::string getID();
  bool hasCoordinates();
  
  friend std::ostream& operator<<(std::ostream&, const Bead&);
  friend bool operator<(const Bead&, const Bead&);
  friend double operator-(const Bead&, const Bead&);
  friend bool operator==(const Bead&, const Bead&);
  friend bool operator!=(const Bead&, const Bead&);      
  float color [3];
  void setRadius(double);
 private:
  double x;
  double y;
  double z;
  double radius;
  int start;
  int end;

  std::string id;
  bool hasCoord;
  int genomicPos;

  

};

bool beadClash(Bead&, Bead&);

// The distance between two beads.
inline double operator-(const Bead& b1, const Bead& b2) {
  return sqrt(util::square(b1.x-b2.x) + util::square(b1.y-b2.y) + util::square(b1.z-b2.z));
}

#endif
