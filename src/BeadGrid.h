#ifndef GUARD_BEADGRID_H
#define GUARD_BEADGRID_H

#include <vector>
#include <cmath>
#include <stdint.h>

// A spatial hash grid of all beads of a model. Model::isClashing uses it to find the beads near a moved
// bead, instead of comparing the moved bead with every bead of the model.
//
// Space is divided into cubic cells; each bead is kept in the list (bucket) of its cell. Cells are found
// through a hash table, so the beads can be anywhere. Several cells may share a bucket; that only gives
// extra candidates. The grid never decides whether two beads clash: forEachCandidate gives every bead
// that is closer than a given distance (and some more), and the caller tests each one exactly as before.
// Beads whose coordinates are not finite (inf or NaN) are left out, since they can never clash
// (every comparison in util::coordClash is false for them).
//
// The grid keeps its own copy of the coordinates and radii of the beads, so it has to be told when a
// bead moves (moveBead).

class BeadGrid {
 public:
  struct Entry {
    double x, y, z, radius;
    int chromosome;   // index of the bead's chromosome in the model
    unsigned int pos; // position of the bead in its chromosome
    int bucket;       // -1: not in the grid (coordinates not finite)
    int next, prev;   // the other beads in the same bucket (-1: none)
  };
  std::vector<Entry> beads;

  BeadGrid() : cellSize(1), invCellSize(1), mask(0) {}

  // Starts a new grid with the given cell size (> 0) for n beads; add them with addBead.
  void reset(double cell, std::size_t n) {
    cellSize = cell;
    invCellSize = 1 / cell;
    std::size_t size = 1024;
    while(size < 2*n) size *= 2;
    mask = size - 1;
    heads.assign(size, -1);
    beads.clear();
    beads.reserve(n);
  }

  void addBead(double x, double y, double z, double radius, int chromosome, unsigned int pos) {
    Entry e;
    e.x = x; e.y = y; e.z = z; e.radius = radius; e.chromosome = chromosome; e.pos = pos;
    e.bucket = -1; e.next = -1; e.prev = -1;
    beads.push_back(e);
    insert(beads.size()-1);
  }

  // Bead g (index in the order the beads were added) moved to (x, y, z).
  void moveBead(int g, double x, double y, double z) {
    Entry &e = beads[g];
    e.x = x; e.y = y; e.z = z;
    int b = bucketOf(x, y, z);
    if(b != e.bucket) {
      remove(g);
      insert(g);
    }
  }

  // Calls f(g) for every bead g closer than dist to (x, y, z) in each coordinate (and possibly other
  // beads, some more than once), until f returns true. Returns whether f returned true. Gives no beads if
  // x, y, z or dist is not finite (the callers check that first: such a bead can never clash).
  template<typename F> bool forEachCandidate(double x, double y, double z, double dist, F f) const {
    if(not (std::isfinite(x) and std::isfinite(y) and std::isfinite(z) and std::isfinite(dist))) return false;
    int64_t lo[3], hi[3];
    double c[3] = {x, y, z};
    for(int k=0; k!=3; k++) {
      // Rounding in the calculations of the caller and here is covered by a generous margin.
      double margin = 1e-6 * (dist + std::fabs(c[k]));
      lo[k] = cellIndex(c[k] - dist - margin);
      hi[k] = cellIndex(c[k] + dist + margin);
    }
    for(int64_t ix=lo[0]; ix<=hi[0]; ix++) {
      for(int64_t iy=lo[1]; iy<=hi[1]; iy++) {
        for(int64_t iz=lo[2]; iz<=hi[2]; iz++) {
          for(int g = heads[hash(ix, iy, iz)]; g != -1; g = beads[g].next) {
            if(f(g)) return true;
          }
        }
      }
    }
    return false;
  }

 private:
  double cellSize;
  double invCellSize;
  std::size_t mask;
  std::vector<int> heads; // first bead of each bucket (-1: empty)

  // The cell of coordinate v along one axis. Limited to +-2^40, which keeps neighbouring coordinates in
  // the same or neighbouring cells, so that nothing is missed for beads very far away.
  int64_t cellIndex(double v) const {
    const double limit = 1099511627776.0; // 2^40
    double c = std::floor(v * invCellSize);
    if(c < -limit) c = -limit;
    if(c > limit) c = limit;
    return int64_t(c);
  }

  int hash(int64_t ix, int64_t iy, int64_t iz) const {
    uint64_t h = uint64_t(ix) * 0x9E3779B97F4A7C15ULL ^ uint64_t(iy) * 0xC2B2AE3D27D4EB4FULL ^ uint64_t(iz) * 0x165667B19E3779F9ULL;
    h ^= h >> 29;
    return int(h & mask);
  }

  int bucketOf(double x, double y, double z) const {
    if(not (std::isfinite(x) and std::isfinite(y) and std::isfinite(z))) return -1;
    return hash(cellIndex(x), cellIndex(y), cellIndex(z));
  }

  void insert(int g) {
    Entry &e = beads[g];
    e.bucket = bucketOf(e.x, e.y, e.z);
    e.prev = -1;
    e.next = -1;
    if(e.bucket == -1) return;
    e.next = heads[e.bucket];
    if(e.next != -1) beads[e.next].prev = g;
    heads[e.bucket] = g;
  }

  void remove(int g) {
    Entry &e = beads[g];
    if(e.bucket == -1) return;
    if(e.prev != -1) beads[e.prev].next = e.next;
    else heads[e.bucket] = e.next;
    if(e.next != -1) beads[e.next].prev = e.prev;
    e.bucket = -1;
  }
};

#endif
