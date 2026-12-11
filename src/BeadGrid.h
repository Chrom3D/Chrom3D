#ifndef GUARD_BEADGRID_H
#define GUARD_BEADGRID_H

#include <vector>
#include <cmath>
#include <algorithm>
#include <stdint.h>

// A spatial hash grid of beads. Model::isClashing and util::createSelfAvoidingWalk use it to find the
// beads near a bead, instead of comparing that bead with every other bead.
//
// Space is divided into cubic cells; each bead is kept in the bucket of its cell. Cells are found through
// a hash table, so the beads can be anywhere. Several cells may share a bucket; that only gives extra
// candidates. The grid never decides whether two beads clash: forEachCandidate gives (at least) every bead
// that is close enough to clash, and the caller tests each one exactly as before. Whether a bead is found
// depends only on how far the search reaches, not on the size of the cells, which only affects the speed.
//
// A few beads that are much larger than the others (such as a bead for a whole centromere) would make
// every search reach far. At most 32 such beads are kept in a separate list instead, which every search
// goes through, and the search in the grid only reaches as far as the other beads need.
//
// Beads whose coordinates are not finite (inf or NaN) are left out of the grid, since they can never clash
// (every comparison in util::coordClash is false for them).
//
// The grid keeps copies of the coordinates and radii of the beads, next to each other in memory in each
// bucket, so it has to be told when a bead moves (moveBead).

class BeadGrid {
 public:
  struct Entry {
    double x, y, z, radius;
    int chromosome;   // index of the bead's chromosome in the model
    unsigned int pos; // position of the bead in its chromosome
    int id;           // index of the bead in the grid (the order in which the beads were added)
  };

  BeadGrid() : invCellSize(1), maxSmallRadius(0), extraDistance(0), mask(0) {}

  // Starts a new grid for beads with the given radii; add the beads with addBead, in this order. Two beads
  // with radii r1 and r2 are taken to be able to clash when they are closer than |r1| + |r2| + extra.
  // Returns false if a radius is infinite (such a bead clashes with all others; the grid cannot be used).
  bool reset(const std::vector<double> &radii, double extra) {
    std::vector<double> &sizes = sizesBuffer; // the finite |radius| values (a NaN radius can never clash)
    sizes.clear();
    for(std::size_t g=0; g!=radii.size(); g++) {
      if(std::isinf(radii[g])) return false;
      if(not std::isnan(radii[g])) sizes.push_back(std::fabs(radii[g]));
    }
    // Beads larger than maxSmallRadius go to the list of large beads: the largest k beads, if the largest
    // is at least 1.5 times larger than the next ones.
    maxSmallRadius = 0;
    if(not sizes.empty()) {
      std::size_t k = std::min<std::size_t>(32, sizes.size() / 128);
      std::nth_element(sizes.begin(), sizes.end()-1-k, sizes.end());
      maxSmallRadius = sizes[sizes.size()-1-k];
      double maxRadius = *std::max_element(sizes.end()-1-k, sizes.end());
      if(maxRadius <= 1.5 * maxSmallRadius) {
        maxSmallRadius = maxRadius;
      }
    }
    extraDistance = extra;
    // Cells twice as large as the largest distance at which two beads in the grid can clash, so that a
    // search mostly goes through 8 cells. (This was the fastest for the toy example and for a whole genome;
    // smaller cells give fewer beads to compare, but take longer to go through.)
    double cell = 4 * maxSmallRadius + extra;
    if(not (cell > 0 and std::isfinite(cell))) cell = 1; // (any size gives the same beads)
    invCellSize = 1 / cell;

    std::size_t size = 1024;
    while(size < 2*radii.size()) size *= 2;
    mask = size - 1;
    if(buckets.size() == size) {
      for(std::size_t b=0; b!=size; b++) buckets[b].clear(); // (keeps their memory)
    }
    else {
      buckets.assign(size, std::vector<Entry>());
    }
    large.clear();
    isLarge.clear();
    for(std::size_t g=0; g!=radii.size(); g++) {
      isLarge.push_back(std::fabs(radii[g]) > maxSmallRadius);
    }
    info.clear();
    slots.clear();
    return true;
  }

  // Adds the next bead; its radius must be the one given to reset.
  void addBead(double x, double y, double z, double radius, int chromosome, unsigned int pos) {
    Entry e;
    e.x = x; e.y = y; e.z = z; e.radius = radius; e.chromosome = chromosome; e.pos = pos;
    e.id = int(info.size());
    info.push_back(e);
    Slot s = {NOT_IN_GRID, -1};
    slots.push_back(s);
    insert(e);
  }

  int numberOfBeads() const { return int(info.size()); }

  // Bead g (index in the order the beads were added) moved to (x, y, z).
  void moveBead(int g, double x, double y, double z) {
    Slot &s = slots[g];
    if(s.bucket == IN_LARGE_LIST) {
      Entry &e = large[s.index];
      e.x = x; e.y = y; e.z = z;
      return;
    }
    int b = bucketOf(x, y, z);
    if(b != NOT_IN_GRID and b == s.bucket) {
      Entry &e = buckets[b][s.index];
      e.x = x; e.y = y; e.z = z;
      return;
    }
    remove(g);
    Entry e = info[g];
    e.x = x; e.y = y; e.z = z;
    insert(e);
  }

  // Calls f(e) for the Entry e of every bead that is close enough to clash with a bead at (x, y, z) with
  // the given radius (and possibly of other beads, some more than once), until f returns true. Returns
  // whether f returned true. Gives no beads if x, y, z or radius is not finite (the callers check that
  // first: such a bead can never clash).
  template<typename F> bool forEachCandidate(double x, double y, double z, double radius, F f) const {
    if(not (std::isfinite(x) and std::isfinite(y) and std::isfinite(z) and std::isfinite(radius))) return false;
    for(std::size_t i=0; i!=large.size(); i++) {
      if(f(large[i])) return true;
    }
    // The beads in the grid that can clash are closer than dist in each coordinate:
    double dist = std::fabs(radius) + maxSmallRadius + extraDistance;
    int64_t lo[3], hi[3];
    double c[3] = {x, y, z};
    double nCells = 1;
    for(int k=0; k!=3; k++) {
      // Rounding in the calculations of the caller and here is covered by a generous margin.
      double margin = 1e-6 * (dist + std::fabs(c[k]));
      lo[k] = cellIndex(c[k] - dist - margin);
      hi[k] = cellIndex(c[k] + dist + margin);
      nCells *= double(hi[k] - lo[k] + 1);
    }
    if(nCells > double(buckets.size())) { // (only possible with very unequal radii) go through all buckets
      for(std::size_t b=0; b!=buckets.size(); b++) {
        if(forEachInBucket(buckets[b], f)) return true;
      }
      return false;
    }
    for(int64_t ix=lo[0]; ix<=hi[0]; ix++) {
      for(int64_t iy=lo[1]; iy<=hi[1]; iy++) {
        for(int64_t iz=lo[2]; iz<=hi[2]; iz++) {
          if(forEachInBucket(buckets[hash(ix, iy, iz)], f)) return true;
        }
      }
    }
    return false;
  }

 private:
  static const int NOT_IN_GRID = -1;   // (coordinates not finite)
  static const int IN_LARGE_LIST = -2;
  struct Slot {
    int bucket; // or NOT_IN_GRID or IN_LARGE_LIST
    int index;  // position in the bucket or in the list of large beads
  };
  double invCellSize;
  double maxSmallRadius; // the largest |radius| of the beads in the grid (not in the list of large beads)
  double extraDistance;
  std::size_t mask;
  std::vector<std::vector<Entry> > buckets;
  std::vector<double> sizesBuffer; // (kept to reuse its memory)
  std::vector<Entry> large; // the large beads
  std::vector<bool> isLarge;
  std::vector<Entry> info;  // each bead as it was added (its radius, chromosome and position)
  std::vector<Slot> slots;  // where each bead is

  template<typename F> static bool forEachInBucket(const std::vector<Entry> &bucket, F &f) {
    for(std::size_t i=0; i!=bucket.size(); i++) {
      if(f(bucket[i])) return true;
    }
    return false;
  }

  // The cell of coordinate v along one axis. Limited to +-2^40, which keeps neighbouring coordinates in
  // the same or neighbouring cells, so that nothing is missed for beads very far away.
  int64_t cellIndex(double v) const {
    const double limit = 1099511627776.0; // 2^40
    double c = std::floor(v * invCellSize);
    if(c < -limit) c = -limit;
    if(c > limit) c = limit;
    return int64_t(c);
  }

  // The sum of the three products, not their XOR: with XOR, many cells near each other shared a bucket. In
  // a whole-genome structure (MCF10A), 744 occupied cells fell into 514 buckets with XOR and into 741 with
  // the sum, and a search went through 139 beads on average with XOR, 78 with the sum (77 are in the cells
  // searched). Which beads are found does not depend on the hash, only how many extra beads come with them.
  int hash(int64_t ix, int64_t iy, int64_t iz) const {
    uint64_t h = uint64_t(ix) * 0x9E3779B97F4A7C15ULL + uint64_t(iy) * 0xC2B2AE3D27D4EB4FULL + uint64_t(iz) * 0x165667B19E3779F9ULL;
    h ^= h >> 29;
    return int(h & mask);
  }

  int bucketOf(double x, double y, double z) const {
    if(not (std::isfinite(x) and std::isfinite(y) and std::isfinite(z))) return NOT_IN_GRID;
    return hash(cellIndex(x), cellIndex(y), cellIndex(z));
  }

  void insert(const Entry &e) {
    Slot &s = slots[e.id];
    if(isLarge[e.id]) {
      s.bucket = IN_LARGE_LIST;
      s.index = int(large.size());
      large.push_back(e);
      return;
    }
    s.bucket = bucketOf(e.x, e.y, e.z);
    s.index = -1;
    if(s.bucket == NOT_IN_GRID) return;
    s.index = int(buckets[s.bucket].size());
    buckets[s.bucket].push_back(e);
  }

  void remove(int g) { // (not used for large beads)
    Slot &s = slots[g];
    if(s.bucket == NOT_IN_GRID) return;
    std::vector<Entry> &bucket = buckets[s.bucket];
    bucket[s.index] = bucket.back(); // move the last bead of the bucket into its place
    slots[bucket[s.index].id].index = s.index;
    bucket.pop_back();
    s.bucket = NOT_IN_GRID;
    s.index = -1;
  }
};

#endif
