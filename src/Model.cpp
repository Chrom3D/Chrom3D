#include "Model.h"
#include "Util.h"
#include <assert.h>
#include <typeinfo>
#include <stdexcept>
#include <set>
#include <functional>


using namespace std;


Model::Model(string modelName, uint seed /*=1234*/) {
  name=modelName;
  randEngine.seed(seed);
  centerBead.setCoordinates(0,0,0);
  hasNucleus=false;
  beadIdsUnique=false;
  gridValid=false;
  gridUsable=false;

}
vector<Chromosome>::iterator Model::begin() {
  return chromosomes.begin();
}

vector<Chromosome>::iterator Model::end() {
  return chromosomes.end();
}



void Model::updateBeadMap() {
  this->getBead.clear();
  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer; 
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    for(beaditer = chriter->begin(); beaditer != chriter->end(); beaditer++) {
      getBead[beaditer->getID()] = &(*beaditer);
    }
  }
}


void Model::addChromosome(Chromosome chr) {
  assert ( find(chromosomes.begin(), chromosomes.end(), chr) == chromosomes.end() ); // Chromosomes must be unique
  // Assert that all Bead IDS ARE UNIQUE HERE AND NOT FOUND ON ANY CHR HERE
  chromosomes.push_back(chr);
  this->updateBeadMap();
  gridValid = false;
  //hasUpdatedHashMap = false;
}

// Index of chr in the model, or -1 if chr is not one of the model's chromosomes.
int Model::chromosomeIndex(Chromosome &chr) {
  std::less<const Chromosome*> before;
  if(chromosomes.empty() or before(&chr, &chromosomes.front()) or before(&chromosomes.back(), &chr)) {
    return -1;
  }
  return &chr - &chromosomes.front();
}

void Model::addConstraint(Constraint constraint) {
  pair<string, string> beadIds = constraint.getBeadIDs();
  constraints[beadIds.first].push_back(constraint);
  //constraints[beadIds.second].push_back(constraint);  
}

void Model::addConstraint(string beadId1, string beadId2, double targetDistance, ConstraintType ct /*=REGULAR*/, double springConstant /*=1*/, double lowerBound /*=0*/, double upperBound /*=INF*/) {
  assert(getBead.find(beadId1) != getBead.end()); 
  assert(getBead.find(beadId2) != getBead.end()); 
  Bead* b1 = getBead[beadId1];
  Bead* b2 = getBead[beadId2];
  this->addConstraint(Constraint(b1, b2, targetDistance, ct, springConstant, lowerBound, upperBound));
}

void Model::addInteractionConstraint(string beadId1, string beadId2, double springConstant /*=1*/, ConstraintType interactionType/*= INTERACTION*/) {
  assert(getBead.find(beadId1) != getBead.end()); 
  assert(getBead.find(beadId2) != getBead.end());
  assert(interactionType == INTERACTION || interactionType == INTERACTION_INTRA || interactionType == INTERACTION_INTER);

  Bead* b1 = getBead[beadId1];
  Bead* b2 = getBead[beadId2];
  this->addConstraint(beadId1, beadId2, b1->getRadius()+b2->getRadius(), interactionType, springConstant);
}

void Model::addInteractionDistanceConstraint(string beadId1, string beadId2, double beadPairDesiredDistance, double springConstant /*=1*/) {
  assert(getBead.find(beadId1) != getBead.end()); 
  assert(getBead.find(beadId2) != getBead.end());

  Bead* b1 = getBead[beadId1];
  Bead* b2 = getBead[beadId2];
  this->addConstraint(beadId1, beadId2, b1->getRadius()+b2->getRadius() + beadPairDesiredDistance, INTERACTION_DIST, springConstant);
}


void Model::addInteractionLowerDistanceConstraint(string beadId1, string beadId2, double beadPairDesiredDistance, double springConstant /*=1*/) {
  assert(getBead.find(beadId1) != getBead.end()); 
  assert(getBead.find(beadId2) != getBead.end());

  Bead* b1 = getBead[beadId1];
  Bead* b2 = getBead[beadId2];
  this->addConstraint(beadId1, beadId2, b1->getRadius()+b2->getRadius() + beadPairDesiredDistance, INTERACTION_DIST, springConstant, 0, b1->getRadius()+b2->getRadius() + beadPairDesiredDistance);
}

void Model::addInteractionUpperDistanceConstraint(string beadId1, string beadId2, double beadPairDesiredDistance, double springConstant /*=1*/) {
  assert(getBead.find(beadId1) != getBead.end()); 
  assert(getBead.find(beadId2) != getBead.end());

  Bead* b1 = getBead[beadId1];
  Bead* b2 = getBead[beadId2];
  this->addConstraint(beadId1, beadId2, b1->getRadius()+b2->getRadius() + beadPairDesiredDistance, INTERACTION_DIST, springConstant, b1->getRadius()+b2->getRadius() + beadPairDesiredDistance);
}


// Method addBoundary Constraint is not used at the moment
void Model::addBoundaryConstraint(string beadId, double boundaryRadius, double springConstant /*=1*/) {
  assert(getBead.find(beadId) != getBead.end()); 
  Bead* b1 = getBead[beadId];  
  this->addConstraint(Constraint(b1, &(this->centerBead), boundaryRadius, BOUNDARY, springConstant));
}


void Model::addNucleusConstraint(string beadId, double springConstant /*=1*/) {
  assert(getBead.find(beadId) != getBead.end()); 
  assert(this->hasNucleus);
  Bead* b1 = getBead[beadId];  
  this->addConstraint(Constraint(b1, &(this->centerBead), this->nucleusRadius - b1->getRadius(), NUCLEUS, springConstant, this->nucleusRadius - b1->getRadius()));
}

void Model::addPeripheryConstraint(string beadId, double springConstant /*=1*/) {
  assert(this->hasNucleus);
  assert(getBead.find(beadId) != getBead.end()); 
  Bead* b1 = getBead[beadId];  
  this->addConstraint(Constraint(b1, &(this->centerBead), this->nucleusRadius - b1->getRadius(), PERIPHERY, springConstant));
}

void Model::addCenterConstraint(string beadId, double springConstant /*=1*/) {
  assert(getBead.find(beadId) != getBead.end()); 
  Bead* b1 = getBead[beadId];  
  this->addConstraint(Constraint(b1, &(this->centerBead), 0, CENTER, springConstant));
}




void Model::setNucleusRadius(double r) {
  assert(r > 0);
  nucleusRadius = r;
  hasNucleus = true;
}

void Model::reweightConstraints(ConstraintType ct, double newSpringConstant) {
  map<string,vector<Constraint> >::iterator cm_it;
  vector<Constraint>::iterator c_it;   
  for(cm_it = constraints.begin(); cm_it != constraints.end(); cm_it++) {
      for(c_it = cm_it->second.begin(); c_it != cm_it->second.end();c_it++) {
        if(c_it->constType == ct) {
	  c_it->k = newSpringConstant;
      }
    }
  }
}

void Model::switchConstraints(ConstraintType ct, bool switchOn) {
  
  map<string,vector<Constraint> >::iterator cm_it;
  vector<Constraint>::iterator c_it; 
  pair<string, string> beadIds;
  
  if(switchOn){

    for(cm_it = constraintsOFF.begin(); cm_it != constraintsOFF.end(); cm_it++) {

      for(c_it = cm_it->second.begin(); c_it != cm_it->second.end();) {

        if(c_it->constType == ct) {
          beadIds = c_it->getBeadIDs();
          // First, copy all constraint pointers to the "ON" map (NOTE! We should check whether the constraint is already in the list) 
          constraints[beadIds.first].push_back(*c_it);
          // Erase the constraint from the "OFF" map vector for that bead
          cm_it->second.erase(c_it);
        }
        else {
          c_it++;
        }
      }
    }
  }
  else {

    for(cm_it = constraints.begin(); cm_it != constraints.end(); cm_it++) {

      for(c_it = cm_it->second.begin(); c_it != cm_it->second.end();) {

        if(c_it->constType == ct) {
          beadIds = c_it->getBeadIDs();
          // First, copy all constraint pointers to the "OFF" map (NOTE! We should check whether the constraint is already in the list) 
          constraintsOFF[beadIds.first].push_back(*c_it);
          // Erase the constraint from the "OFF" map vector for that bead
          cm_it->second.erase(c_it);
        }
        else {
          c_it++;
        }
      }
    }
  }
}


double Model::getLossScore() {
  map<string,vector<Constraint> >::iterator it1;
  vector<Constraint>::iterator it2;  
  double res = 0;
  string constraintType;
  for(it1 = constraints.begin(); it1 != constraints.end(); it1++) {
      for(it2 = it1->second.begin(); it2 != it1->second.end(); it2++) {
	constraintType = it2->getConstraintType();
	if(constraintType == "INTERACTION" || constraintType == "INTERACTION_DIST" || constraintType == "INTERACTION_INTRA" || constraintType == "INTERACTION_INTER") {
	  res += it2->eval()/2;
	}
	else {
	  res += it2->eval();
	}
      }
  }
  return res; 
}

double Model::getLossScore(ConstraintType ctype) {
  map<string,vector<Constraint> >::iterator it1;
  vector<Constraint>::iterator it2;  
  double res = 0;
  string constraintType;
  for(it1 = constraints.begin(); it1 != constraints.end(); it1++) {
      for(it2 = it1->second.begin(); it2 != it1->second.end(); it2++) {
	if(it2->constType == ctype) {
	  constraintType = it2->getConstraintType();
	  if(constraintType == "INTERACTION" || constraintType == "INTERACTION_DIST" || constraintType == "INTERACTION_INTRA" || constraintType == "INTERACTION_INTER") {
	   res += it2->eval()/2;
	  }
	  else {
	    res += it2->eval();
	  }
	}
      }
  }
  return res; 
}




// getPartialLossScore and calculateScorePerConstraint go through the constraints of the beads
// startPos..endPos of a chromosome (the beads of a move) and need to know, for each constraint, whether
// both of its beads are in the move. Earlier versions looked up constraints[bead ID] for every bead and
// searched the beads of the move for each constraint's beads by ID (comparing strings), which took most
// of the run time. The functions below give the same constraints, in the same order, and the same
// answers, faster:
// - constraintsOfBead uses constraintLists, which points to constraints[bead ID] of every bead. The
//   vectors in the map stay where they are (elements of a std::map do not move), also when constraints
//   are added or switched on and off, so the pointers only need to be made again when chromosomes or
//   beads are added.
// - bothBeadsInMove checks whether the constraint's second bead lies in memory between the first and the
//   last bead of the move. (Its first bead is always in the move: a constraint is stored under the ID of
//   its first bead.) That is the same as searching by ID when every bead ID is unique and differs from
//   that of centerBead ("NA"). If not, or if chr is not one of the model's chromosomes, the beads are
//   searched by ID as before.

// Index of chr in the model if the faster way can be used for a move of chr, otherwise -1.
int Model::moveChromosomeIndex(Chromosome &chr) {
  int c = chromosomeIndex(chr);
  if(c < 0) {
    return -1;
  }
  if(constraintLists.size() != chromosomes.size() or constraintLists[c].size() != chr.size()) {
    // Make constraintLists (again). This adds an empty vector to constraints for each bead without
    // constraints, as constraints[bead ID] did before; empty vectors add nothing to any score.
    constraintLists.clear();
    set<string> ids;
    ids.insert(centerBead.getID());
    beadIdsUnique = true;
    for(vector<Chromosome>::iterator chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
      vector<vector<Constraint>*> lists;
      for(BeadIterator beaditer = chriter->begin(); beaditer != chriter->end(); beaditer++) {
        lists.push_back(&constraints[beaditer->getID()]);
        if(not ids.insert(beaditer->getID()).second) {
          beadIdsUnique = false;
        }
      }
      constraintLists.push_back(lists);
    }
  }
  return beadIdsUnique ? c : -1;
}

// The constraints of bead pos of chr. chrIndex is the result of moveChromosomeIndex(chr).
vector<Constraint>& Model::constraintsOfBead(Chromosome &chr, int chrIndex, uint pos) {
  if(chrIndex < 0) {
    return constraints[chr[pos].getID()];
  }
  return *constraintLists[chrIndex][pos];
}

// Are both beads of constraint c (a constraint of a bead in the move) among the beads startPos..endPos
// of chr? chrIndex is the result of moveChromosomeIndex(chr), first and last are &chr[startPos] and
// &chr[endPos].
bool Model::bothBeadsInMove(Constraint &c, Chromosome &chr, int chrIndex, uint startPos, uint endPos, const Bead *first, const Bead *last) {
  if(chrIndex < 0) {
    return (find(chr.begin()+startPos, chr.begin()+endPos+1, *(c.bead1)) != chr.begin()+endPos+1) and (find(chr.begin()+startPos, chr.begin()+endPos+1, *(c.bead2)) != chr.begin()+endPos+1);
  }
  std::less<const Bead*> before;
  return not before(c.bead2, first) and not before(last, c.bead2);
}

double Model::getPartialLossScore(Chromosome &chr, uint startPos, uint endPos) {
  vector<Constraint>::iterator it2;
  double res = 0;
  int chrIndex = moveChromosomeIndex(chr);
  const Bead *first = &chr[startPos];
  const Bead *last = &chr[endPos];
  for(uint pos = startPos; pos != endPos+1; pos++) {
    vector<Constraint> &beadConstraints = constraintsOfBead(chr, chrIndex, pos);
    for(it2 = beadConstraints.begin(); it2 != beadConstraints.end(); it2++) {
      // Within a local evaluation of the loss score, any pair of beads with interactions between them (inside the move), will be counted twice. Therefore, we need to divide (by 2) the loss-score of each constraint belonging to such  pairs. (Note that e.g. Nucleus constraints will never be down-weighted like this, since the centerBead is never inside the local move, and that is the intended behavior, since there is only one of those):
      if (bothBeadsInMove(*it2, chr, chrIndex, startPos, endPos, first, last)) {
	res += it2->eval() / 2;
      }
      else {
	res += it2->eval();
      }
    }
  }
  return res;
}

void Model::addRandomizer(Randomizer* randomizer, double weight/*=1.0*/) {
  randomizers.push_back(std::unique_ptr<Randomizer>(randomizer));
  randomizerWeights.push_back(weight);
}

void Model::removeAllRandomizers() {
  
  randomizers.clear();
  
  randomizerWeights.clear();
}


// Proposes a move without clashes and puts it in result. Returns false if none was found in maxAttempts
// attempts. (proposeMove throws util::MoveException then. That was used at every step, but throwing
// takes much longer than proposing a move, and many proposed moves clash.)
bool Model::tryProposeMove(std::unique_ptr<Move> &result, uint maxAttempts/*=1*/) {
  assert(this->randomizers.size() > 0);
  uint iRand = weightedSamplePos(randomizerWeights, randEngine);
  uint iChr = util::unif_int(0, chromosomes.size()-1, randEngine);
  for(uint i=0; i!=maxAttempts; i++) {
    Move mov = randomizers[iRand]->randomize(chromosomes[iChr], randEngine);
    if(mov.mat.size1()!=0) {
      mov.validate();
      if (not isClashing(mov)) {
        result.reset(new Move(std::move(mov)));
        return true;
      }
    }
  }
  return false;
}

Move Model::proposeMove(uint maxAttempts/*=1*/) {
  std::unique_ptr<Move> mov;
  if(not tryProposeMove(mov, maxAttempts)) {
    throw util::MoveException();
  }
  return *mov;
}


// isClashing: does the move make a bead clash with another bead? A moved bead is compared with the beads
// of its chromosome outside the move ("intrachromosomal") and, unless onlyIntra, with all beads of the
// other chromosomes ("interchromosomal", with the other bead's radius reduced by 1e-8). Earlier versions
// compared each moved bead with all these beads (isClashingAllBeads, still used when the grid cannot be
// used). Now the grid (see BeadGrid.h) gives the beads near each moved bead, and only those are compared,
// in the same way. Beads that are not near cannot clash, so the answer is the same.
//
// The grid is made from the coordinates of the beads when it is first needed and then follows the moves
// accepted with Model::accept. It is made again after chromosomes are added or bead sizes are rescaled.
// Coordinates of the model's beads must not be changed in other ways while the model is used.
void Model::updateGrid() {
  gridValid = true;
  vector<double> radii;
  set<string> names;
  bool namesUnique = true;
  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    if(not names.insert(chriter->getName()).second) {
      namesUnique = false;
    }
    for(beaditer = chriter->begin(); beaditer != chriter->end(); beaditer++) {
      radii.push_back(beaditer->getRadius());
    }
  }
  // The interchromosomal test skips the chromosomes with the same name as the moved one; with unique names
  // that is just the moved chromosome. Two beads can only clash when they are closer than the sum of their
  // radii, plus 1e-8 (the interchromosomal test reduces a radius by that). The grid cannot be used with an
  // infinite radius (reset returns false).
  gridUsable = namesUnique and grid.reset(radii, 0.00000001);
  if(not gridUsable) {
    return;
  }
  chromosomeOffsets.clear();
  for(uint c=0; c!=chromosomes.size(); c++) {
    chromosomeOffsets.push_back(grid.numberOfBeads());
    for(uint pos=0; pos!=chromosomes[c].size(); pos++) {
      Bead &b = chromosomes[c][pos];
      grid.addBead(b.getX(), b.getY(), b.getZ(), b.getRadius(), c, pos);
    }
  }
}

bool Model::isClashing(Move &mov, bool onlyIntra /*=false*/) {
  if(not gridValid) {
    updateGrid();
  }
  const int c = chromosomeIndex(mov.chr);
  if(c < 0 or not gridUsable) {
    return isClashingAllBeads(mov, onlyIntra);
  }
  const uint start = mov.start;
  const uint stop = mov.stop;
  uint movSize = (mov.stop-mov.start)+1;
  for(uint i=0; i!=movSize; i++) {
    const double moveX=mov.mat(i,0);
    const double moveY=mov.mat(i,1);
    const double moveZ=mov.mat(i,2);
    const double moveRadius=mov.chr[mov.start+i].getRadius();
    if(not (std::isfinite(moveX) and std::isfinite(moveY) and std::isfinite(moveZ) and std::isfinite(moveRadius))) {
      continue; // can never clash: every comparison in util::coordClash is false
    }
    bool clash = grid.forEachCandidate(moveX, moveY, moveZ, moveRadius, [&](const BeadGrid::Entry &b) {
      if(b.chromosome == c) {
        if(b.pos >= start and b.pos <= stop) {
          return false; // a bead of the move itself
        }
        return util::coordClash(b.x, b.y, b.z, moveX, moveY, moveZ, b.radius, moveRadius); // intrachromosomal
      }
      if(onlyIntra) {
        return false;
      }
      return util::coordClash(b.x, b.y, b.z, moveX, moveY, moveZ, b.radius-0.00000001, moveRadius); // interchromosomal
    });
    if(clash) {
      return true;
    }
  }
  return false;
}

bool Model::isClashingAllBeads(Move &mov, bool onlyIntra) {

  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;

  uint movSize = (mov.stop-mov.start)+1;
  for(uint i=0; i!=movSize; i++) {
    double moveX=mov.mat(i,0);
    double moveY=mov.mat(i,1);
    double moveZ=mov.mat(i,2);
    double moveRadius=mov.chr[mov.start+i].getRadius();

    // INTRACHROMOSOMAL
    // "left" part:
    for(beaditer = mov.chr.begin(); beaditer != mov.begin(); beaditer++) {
      if(util::coordClash(beaditer->getX(),beaditer->getY(), beaditer->getZ(), moveX, moveY, moveZ, beaditer->getRadius(), moveRadius)) {
        return true;
      }
    }
    // "Right" part:
    for(beaditer = mov.end()+1; beaditer != mov.chr.end(); beaditer++) {
      if(util::coordClash(beaditer->getX(),beaditer->getY(), beaditer->getZ(), moveX, moveY, moveZ, beaditer->getRadius(), moveRadius)) {
        return true;
      }
    }
  }
    
  if(onlyIntra) {
    return false;
  }

  // INTERCHROMOSOMAL
  for(uint i=0; i!=movSize; i++) {
    double moveX=mov.mat(i,0);
    double moveY=mov.mat(i,1);
    double moveZ=mov.mat(i,2);
    double moveRadius=mov.chr[mov.start+i].getRadius();
    for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
      if(*chriter != mov.chr) { 
        for(beaditer = chriter->begin(); beaditer != chriter->end(); beaditer++) {
          if(util::coordClash(beaditer->getX(),beaditer->getY(), beaditer->getZ(), moveX, moveY, moveZ, beaditer->getRadius()-0.00000001, moveRadius)) {
            return true;
          }
        }
      }
    }
  }
  return false;
}

bool Model::detectClash(){

  vector<Chromosome>::iterator chriter1; 
  vector<Chromosome>::iterator chriter2;  
  BeadIterator beaditer1;
  BeadIterator beaditer2;
  
  for(chriter1 = chromosomes.begin(); chriter1 != chromosomes.end(); chriter1++) {
    for(beaditer1 = chriter1->begin(); beaditer1 != chriter1->end(); beaditer1++) {
      for(chriter2 = chromosomes.begin(); chriter2 != chromosomes.end(); chriter2++) {
        for(beaditer2 = chriter2->begin(); beaditer2 != chriter2->end(); beaditer2++) {
          if(*beaditer1 != *beaditer2) { 
            
            if(util::coordClash(beaditer1->getX(),beaditer1->getY(), beaditer1->getZ(), beaditer2->getX(),beaditer2->getY(), beaditer2->getZ(), beaditer1->getRadius(), beaditer2->getRadius())) {              
	      return true;
            }
          }
        }
      }
    }
  }

  
  return false; 
}

// (weights is no longer copied at every call: the cumulative sums go to a vector that is kept.)
uint weightedSamplePos(const std::vector<double> &weights, ENG &eng) {  
  static std::vector<double> cumSumWeights;
  double weightSum = accumulate(weights.begin(), weights.end(), 0); // (adds up as int, as before)
  cumSumWeights.resize(weights.size());
  partial_sum(weights.begin(), weights.end(), cumSumWeights.begin());
  double rnd = util::unif_real(0.0,weightSum, eng);
  uint pos = std::lower_bound(cumSumWeights.begin(), cumSumWeights.end(), rnd) - cumSumWeights.begin();
  return pos;
}



Move Model::accept(Move &mov) { // Accepts the coordinates of mov, returns the coordinates of the altered beads (as a new Move).
  Move oldStructure(mov.chr);
  oldStructure.start = mov.start;
  oldStructure.stop = mov.stop;
  
  uint movSize = (mov.stop-mov.start)+1;
  CoordinateMatrix oldMat(movSize,3);
  const int c = (gridValid and gridUsable) ? chromosomeIndex(mov.chr) : -1; // the grid follows the move
  for(uint i=0; i!=movSize; i++) {
    // Store old coordinates:
    oldMat(i,0) = mov.chr[mov.start+i].getX();
    oldMat(i,1) = mov.chr[mov.start+i].getY();
    oldMat(i,2) = mov.chr[mov.start+i].getZ();
    // Set new coordinates:
    mov.chr[mov.start+i].setCoordinates(mov.mat(i,0), mov.mat(i,1), mov.mat(i,2));
    if(c >= 0) {
      grid.moveBead(chromosomeOffsets[c] + mov.start + i, mov.mat(i,0), mov.mat(i,1), mov.mat(i,2));
    }
  }
  oldStructure.mat = std::move(oldMat);
  
  return oldStructure;
}


void Model::writePDB(string modelName) {
  stringstream res;

  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;
  std::ofstream myfile;

  uint counter;
  std::string filename; 
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    counter = 1;
    filename = modelName + "/" + chriter->getName() + ".pdb";
    myfile.open(filename.c_str());
    res.str(""); //Clearing the stringstream
    for(beaditer = chriter->begin(); beaditer != chriter->end(); beaditer++) {
      res << "ATOM" << std::setw(7) << counter << std::setw(4) << "CA" << std::setw(5) << "MET" << std::setw(6) << counter << std::setw(12) << std::setprecision(4) << beaditer->getX() << std::setw(8) << std::setprecision(4) <<  beaditer->getY() << std::setw(8) << std::setprecision(4) << beaditer->getZ() << std::setw(6) << "1.00" << std::setw(6) << "0.00" << std::setw(12) << "C" << endl;
      counter++;
      }
      for(uint i = 1;i<counter-1;i++)
	  res << "CONECT" << std::setw(5) << i << std::setw(5) << i+1 << endl;
      res << "END" << endl;
      myfile << res.str();
      myfile.close();  
    }
 }


string Model::getCMM() {
  stringstream res;

  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;
  double smallestBead = numeric_limits<double>::infinity();
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    for(beaditer = chriter->begin(); beaditer != chriter->end(); beaditer++) {
      if(beaditer->getRadius() < smallestBead) {
	smallestBead = beaditer->getRadius();
      }
    }
  }
  
  double linkRadius = smallestBead * 0.5;

  res << "<marker_set name=\"" <<  this->name << "\">" << endl;
  uint counter = 0;
  string prevChr;
  uint prevId=0;
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    for(beaditer = chriter->begin(); beaditer != chriter->end(); beaditer++) {
      res << "<marker id=\"" << counter << "\" x=\"" << beaditer->getX() << "\" y=\"" << beaditer->getY() << "\" z=\"" << beaditer->getZ() << "\" radius=\"" << beaditer->getRadius() << "\" r=\"" << beaditer->color[0] << "\" g=\"" << beaditer->color[1] << "\" b=\"" << beaditer->color[2] << "\" chrID=\"" << chriter->getName() << "\" beadID=\"" << beaditer->getID() << "\"/>" << endl;

      if(prevChr == chriter->getName()) {
	res << "<link id1=\"" << prevId << "\" id2=\"" << counter << "\" r=\"" << beaditer->color[0] << "\" g=\"" << beaditer->color[1] << "\" b=\"" << beaditer->color[2] << "\" radius=\"" << linkRadius << "\"/>" << endl;
      }
      prevChr = chriter->getName();
      prevId = counter;
      counter++;
    }    
  }
  res << "</marker_set>" << endl;
  return res.str();
}

void Model::writeCMM(string fileName) {
  std::ofstream myfile;
  myfile.open(fileName.c_str());
  myfile << this->getCMM();
  myfile.close();
}

void Model::readGtrack(string filename, bool scaleBeadSizes/*=false*/, double nuclearOccupancy /*=0.2*/) {
  string line;
  ifstream myfile(filename.c_str());
  uint line_counter = 0;
  if(!myfile.is_open()) throw std::runtime_error("Gtrack file not found or does not exist");

  typedef std::pair<std::string, std::string> idPair;
  
  vector<string> header;

  map<string,Chromosome> chromosomes;
  map<string, string> beadId2chr;
  vector<string> peripheryIds;
  vector<string> centerIds;
  vector<string> radialIds;
  vector<pair<string,string> > interactionIds;
  set<pair<string,string> > interactionIdSet; // the same pairs as in interactionIds, to find them fast
  vector<pair<string,string> > interactionDistanceIds;
  vector<pair<string,string> > interactionLowerDistanceIds;
  vector<pair<string,string> > interactionUpperDistanceIds;
  //vector<pair<string,string> > nonInteractionDistanceIds;


  std::map<idPair,double> distInfo;
  std::map<string,double> radialDistInfo;
  
  std::map<idPair,double> weightInfo;
  std::map<string,double> peripheryWeight;
  std::map<string,double> centerWeight;

  double beadRadius;
  
  bool hasPeriphery = false;
  bool hasEdges = false;
  bool hasColor = false;
  bool hasBeadRadius = false;
  
  while(getline(myfile,line)) {    
    line_counter++;
    if(line.substr(0,3) == "###") {
      header = util::split(line.substr(3),'\t');
      hasPeriphery = find(header.begin(), header.end(), "periphery") != header.end();
      hasEdges = find(header.begin(), header.end(), "edges") != header.end();
      hasColor = find(header.begin(), header.end(), "color") != header.end();
      hasBeadRadius = find(header.begin(), header.end(), "radius") != header.end();
    }
    if(line.substr(0,1) == "#") { // Ignore comments
      continue;
    }

    if(hasPeriphery) {
      assert(this->hasNucleus);
    }

    
    vector<string> dataLine = util::split(line,'\t');
    map<string, string> fieldParser = util::makeMap(header, dataLine);
    
    
    if (chromosomes.find(fieldParser["seqid"]) == chromosomes.end() ) {
      Chromosome chr(fieldParser["seqid"]);
      chromosomes[fieldParser["seqid"]] = chr;
    }

    beadRadius = 0.5; // Default bead radius size
    if(hasBeadRadius) {
      beadRadius = util::parseNumber<double>(fieldParser["radius"]);
    }

    
    Bead myBead(util::parseNumber<int>(fieldParser["start"]), util::parseNumber<int>(fieldParser["end"]), beadRadius, fieldParser["id"]);
    myBead.setCoordinates(0,0,0); // Coordinates are not defined at this point, set all to zero.
    
    beadId2chr[fieldParser["id"]] = fieldParser["seqid"];
    
    if(hasColor) {
      vector<string> col = util::split(fieldParser["color"], ',');
      myBead.setColor(util::parseNumber<float>(col[0]), util::parseNumber<float>(col[1]), util::parseNumber<float>(col[2]));
    }
        
    chromosomes[fieldParser["seqid"]].addBead(myBead);

    if(hasPeriphery and fieldParser["periphery"] != ".") { 
      
      if (fieldParser["periphery"].find(",") != std::string::npos) { // has periphery-weights
	if( util::split(fieldParser["periphery"], ',')[0] == "1") {
	  peripheryIds.push_back(fieldParser["id"]);
	  peripheryWeight[fieldParser["id"]] = util::parseNumber<double>(util::split(fieldParser["periphery"], ',')[1]);
	}
	else if( util::split(fieldParser["periphery"], ',')[0] == "0") {
	  centerIds.push_back(fieldParser["id"]);
	  centerWeight[fieldParser["id"]] = util::parseNumber<double>(util::split(fieldParser["periphery"], ',')[1]);
	}
	else {
	  //assert(false); // 'periphery' can be either 0 or 1, when a weight is given.
            std::string error_line = util::errorLine(line_counter,filename);
            throw std::logic_error(error_line + "Periphery can be either 0 or 1, when a weight is given.");
	}
      }	// no weights:
      if (fieldParser["periphery"] == "1") {
	peripheryIds.push_back(fieldParser["id"]);
      }
      else if (fieldParser["periphery"] == "0") {
	centerIds.push_back(fieldParser["id"]);
      }
      else if (fieldParser["periphery"] != "."){
	radialDistInfo[fieldParser["id"]] =  util::parseNumber<double>(fieldParser["periphery"]);
        radialIds.push_back(fieldParser["id"]);
      }
    }

    if(hasEdges and fieldParser["edges"] != ".") {
      vector<string> edgeList = util::split(fieldParser["edges"], ';');
      idPair idPair1;
      string b2id;
      for(uint i=0; i!=edgeList.size(); i++) {
        b2id = edgeList[i];
        if(b2id.find("=") == std::string::npos){ // if edge information does not contain edge weights 
          idPair1 = make_pair(fieldParser["id"], b2id);
          //assert(idPair1.first != idPair1.second);	
          if(idPair1.first == idPair1.second)
          {
            std::string error_line = util::errorLine(line_counter,filename);
            throw std::logic_error(error_line + "Same beadId found in the edge column, please check the edge column of the above line");
          }
 
          if(interactionIdSet.insert(idPair1).second)  { // (not in interactionIds yet)
            interactionIds.push_back(idPair1); // idPair2 should not be added here, since addConstraint will add both pairs automatically
          }
        }
        else {// edge information contains edge weights
          b2id = edgeList[i].substr(0,edgeList[i].find("="));
          string edgeInfoAll =  edgeList[i].substr(edgeList[i].find("=")+1);
          idPair1 = make_pair(fieldParser["id"], b2id);
          //assert(idPair1.first != idPair1.second);	
          if(idPair1.first == idPair1.second)
          {
            std::string error_line = util::errorLine(line_counter,filename);
            throw std::logic_error(error_line + "Same beadId found in the edge column, please check the edge column of the above line");
          }
         
          if(edgeInfoAll.find(".") == 0){//No weighting on edges: treat like ordinary interaction
            
            if(interactionIdSet.insert(idPair1).second)  { // (not in interactionIds yet)
              interactionIds.push_back(idPair1); // idPair2 should not be added here, since addConstraint will add both pairs automatically
            }
          }
          else{ // split edge information
            vector<double> edgeInfoDetail = util::splitDbl(edgeInfoAll,',');
	    vector<string> edgeInfoDetailString = util::split(edgeInfoAll,',');
	    if(edgeInfoDetail.size() == 3) { // link information with 0) Distance, 1) Weight and 2) Boundary info
	      //assert(edgeInfoDetailString[2] == "0" or edgeInfoDetailString[2] == "1" or edgeInfoDetailString[2] == ".");
              if(edgeInfoDetailString[2] != "0" and edgeInfoDetailString[2] != "1" and edgeInfoDetailString[2] != ".")
              {
                std::string error_line = util::errorLine(line_counter,filename);
                throw std::logic_error(error_line + "Boundary information value can be 0, 1 or .");
              } 
	      // edgeInfoDetail contains [0]=weight (>0), [1]=distance (>0]), [2]=boundary (0/1). 
	      // If boundary is 1, define distance as the minimum required between the two "interacting" beads. (penalty for smaller distance than this defined distance)
	      // If boundary is 0, use distance as the maximum desired distance between the beads (penalty for larger distance than this defined distance)
	      // If boundary is . (missing), use the given distance as the desired distance (penalty for larger and smaller distances)

	      if(edgeInfoDetailString[2]=="0"){ // UpperBound
		interactionUpperDistanceIds.push_back(idPair1);
	      }
	      else if(edgeInfoDetailString[2]=="1") { // LowerBound
		interactionLowerDistanceIds.push_back(idPair1);
	      }
	      else if(edgeInfoDetailString[2]==".") { // Unbounded
		interactionDistanceIds.push_back(idPair1);
	      }
	      else {
		assert(false);
	      }
	      //assert(edgeInfoDetail[0] >= 0);
              if(edgeInfoDetail[0] < 0)
              {
                std::string error_line = util::errorLine(line_counter,filename);
                throw std::logic_error(error_line + "Weight should be above 0");
              }
	      //assert(edgeInfoDetail[1] >= 0);
              if(edgeInfoDetail[1] < 0)
              {
                std::string error_line = util::errorLine(line_counter,filename);
                throw std::logic_error(error_line + "Distance should be above 0");
              }
	      weightInfo[idPair1] = edgeInfoDetail[0];
	      distInfo[idPair1] = edgeInfoDetail[1];
	    }
	    else if(edgeInfoDetail.size() == 1) { // Only one number, gives the weight on that link.
	      //assert(edgeInfoDetail[0] > 0);
              if(edgeInfoDetail[0] < 0)
              {
                std::string error_line = util::errorLine(line_counter,filename);
                throw std::logic_error(error_line + "Weight should be above 0");
              }
	      interactionIds.push_back(idPair1);
	      interactionIdSet.insert(idPair1);
	      weightInfo[idPair1] = edgeInfoDetail[0];	      
	    }
	    else {
	      //assert(false);
              std::string error_line = util::errorLine(line_counter,filename);
              throw std::logic_error(error_line + "Either only weight or all the information should be specified for a linked bead");
	    }
	    
          }
          
        }
    
      }
    }
  }


  myfile.close();
  

  // Adding the Chromosomes:
  for(map<string,Chromosome>::iterator it = chromosomes.begin(); it != chromosomes.end(); it++) {
    if(not hasColor) {
      double r = util::unif_real(0,1,randEngine);
      double g = util::unif_real(0,1,randEngine);
      double b = util::unif_real(0,1,randEngine);
      it->second.setColor(r,g,b);
    }
    this->addChromosome(it->second);
  }

  // Scale bead-sizes according to nuclear occupancy:
  if(scaleBeadSizes) {
    cerr << "# Rescaled bead sizes from " << this->getNuclearOccupancy();
    this->rescaleBeadSizes(nuclearOccupancy);
    cerr << " to " << this->getNuclearOccupancy() << endl;    
  }
  
  // Adding Interactions:
  for(vector<pair<string,string> >::iterator it = interactionIds.begin();  it != interactionIds.end(); it++) {
    //cout <<it->first << " " << it->second << endl;
    std::map<idPair,double>::iterator itWeight = weightInfo.find(*it);
    double weight = (itWeight != weightInfo.end()) ? itWeight->second : 1;
    if(beadId2chr[it->first] == beadId2chr[it->second]) {
      this->addInteractionConstraint(it->first, it->second, weight, INTERACTION_INTRA);
    }
    else {
      this->addInteractionConstraint(it->first, it->second, weight, INTERACTION_INTER);
    }
  }

  std::map<idPair,double>::iterator itDist;
  std::map<idPair,double>::iterator itWeight;

  // Adding non-bounded distances:
  for(vector<pair<string,string> >::iterator it = interactionDistanceIds.begin();  it != interactionDistanceIds.end(); it++) {    
    itDist = distInfo.find(*it);
    itWeight = weightInfo.find(*it);
       
    this->addInteractionDistanceConstraint(it->first, it->second, itDist->second, itWeight->second);
  }
  
    
  // Adding Lower-bound distances:
  for(vector<pair<string,string> >::iterator it = interactionLowerDistanceIds.begin();  it != interactionLowerDistanceIds.end(); it++) {    
    itDist = distInfo.find(*it);
    itWeight = weightInfo.find(*it);
   
    this->addInteractionLowerDistanceConstraint(it->first, it->second, itDist->second, itWeight->second);
  }

  // Adding Upper-bound distances:
  for(vector<pair<string,string> >::iterator it = interactionUpperDistanceIds.begin();  it != interactionUpperDistanceIds.end(); it++) {    
    itDist = distInfo.find(*it);
    itWeight = weightInfo.find(*it);
   
    this->addInteractionUpperDistanceConstraint(it->first, it->second, itDist->second, itWeight->second);
  }

  
  // Adding periphery:
  double w;
  for(vector<string>::iterator it = peripheryIds.begin();  it != peripheryIds.end(); it++) {
    w = 1.0;
    if(peripheryWeight.find(*it) != peripheryWeight.end()) {
      w = peripheryWeight[*it];
    }
    this->addPeripheryConstraint(*it,w);
  }

  // Adding radial:
  for(vector<string>::iterator it = radialIds.begin();  it != radialIds.end(); it++) {
    this->addBoundaryConstraint(*it, radialDistInfo[*it]);
  }

  // Adding center contraint:
  for(vector<string>::iterator it = centerIds.begin(); it != centerIds.end(); it++) {
    w = 1.0;
    if(centerWeight.find(*it) != centerWeight.end()) {
      w = centerWeight[*it];
    }    
    this->addCenterConstraint(*it,w);
  }

  // Assert all interactions specified twice:

  //assert(interactionSpecifiedSymmetricly(interactionIds));
  if(!interactionSpecifiedSymmetricly(interactionIds))
  {
    throw std::runtime_error("Advanced option: Edge column is not symmetrical for one or more beads. Interacting beads have to be specified twice in the corresponding edge column with the same information.");
  }
  //assert(interactionSpecifiedSymmetricly(interactionDistanceIds));
  if(!interactionSpecifiedSymmetricly(interactionDistanceIds))
  {
    throw std::runtime_error("Advanced option: Edge column is not symmetrical for one or more beads. Interacting beads have to be specified twice in the corresponding edge column with the same information.");
  }
  //assert(interactionSpecifiedSymmetricly(interactionLowerDistanceIds));
  if(!interactionSpecifiedSymmetricly(interactionLowerDistanceIds))
  {
    throw std::runtime_error("Advanced option: Edge column is not symmetrical for one or more beads. Interacting beads have to be specified twice in the corresponding edge column with the same boundary information [0,1,.].");
  }

  if(!interactionSpecifiedSymmetricly(interactionUpperDistanceIds))
  {
    throw std::runtime_error("Advanced option: Edge column is not symmetrical for one or more beads. Interacting beads have to be specified twice in the corresponding edge column with the same boundary information [0,1,.].");
  }

  // Assert all distances and weights specified (equally) twice:
  if(!interactionWeightsSpecifiedSymmetricly(distInfo))
  {
    throw std::runtime_error("Advanced option: Optimal distance specified is not the same for interacting beads. Please verify the edge column.");
  }
  if(!interactionWeightsSpecifiedSymmetricly(weightInfo))
  {
    throw std::runtime_error("Advanced option: Weight specified is not the same for interacting beads. Please verify the edge column.");
  }

  
  
  // Initialize structures randomly:
  
  this->resetAllChromosomes(1000); //, true);

  uint N=this->getNumberOfBeads();
  cerr << "# chromosomes: " << chromosomes.size() << endl;
  cerr << "# beads: " << N << endl;
  cerr << "# interactions: " << interactionIds.size() / 2 << endl; // Divide by 2, since each interact. is specified twice.
  cerr << "# interactions with given weight: " << weightInfo.size()  / 2 << endl;
  cerr << "# non-bounded interactions with given distance: " << interactionDistanceIds.size()  / 2 << endl;
  cerr << "# upper-bounded interactions with given distance: " << interactionUpperDistanceIds.size()  / 2 << endl;
  cerr << "# lower-bounded interactions with given distance: " << interactionLowerDistanceIds.size()  / 2 << endl;
  cerr << "# periphery beads: " << peripheryIds.size() << endl;
  cerr << "# periphery beads (with weights): " << peripheryWeight.size() << endl;
  cerr << "# center beads: " << centerIds.size() << endl;
  cerr << "# center beads (with weights): " << centerWeight.size() << endl;  

  }

double Model::getTotalChrLength() {
  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;
  double res = 0;
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    for(beaditer=chriter->begin(); beaditer!=chriter->end(); beaditer++) {
      res += beaditer->getRadius() * 2;
    }
  }
  return res;
}

uint Model::getNumberOfBeads() {
  vector<Chromosome>::iterator chriter;
  uint res = 0;
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    res += chriter->size();
  }
  return res;
}


uint Model::numberOfChromosomes() {
  return chromosomes.size();
}


void Model::resetAllChromosomes(uint maxAttempts /*=1000*/) { //, bool updateClash /*=false*/) {
  vector<Chromosome>::iterator chriter;
  double L = (this->getTotalChrLength() / this->numberOfChromosomes()) * 0.1;
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    vector<double> radii;
    Move mov(*chriter);
    BeadIterator beaditer;
    for(beaditer=chriter->begin(); beaditer!=chriter->end(); beaditer++) {
      radii.push_back(beaditer->getRadius());
    }
    mov.start = 0;
    mov.stop = chriter->size()-1;
    for(uint i=0; i!=maxAttempts; i++) {
      CoordinateVector origin(3);
      origin(0) = util::unif_real(-L, L, randEngine);
      origin(1) = util::unif_real(-L, L, randEngine);
      origin(2) = util::unif_real(-L, L, randEngine);
      CoordinateMatrix mat = util::createSelfAvoidingWalk(radii, origin, randEngine);
      
      if(mat.size1()!=0){
        mov.mat = std::move(mat);
        mov.validate();
        if (not isClashing(mov)) {
	  //cerr << "# " << chriter->getName() << " done!" << endl;
	  Move old = this->accept(mov); //, updateClash);
	  break;
        }
      }
    }
  }  
}

void Model::addNucleusConstraints(double springConstant /*=1*/) {
  assert(this->hasNucleus);
  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;  
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    for(beaditer=chriter->begin(); beaditer!=chriter->end(); beaditer++) {
      this->addNucleusConstraint(beaditer->getID(),springConstant);
    }
  }
}

//
//void Model::addBoundaryConstraints(double springConstant /*=1*/) {
//  assert(this->hasNucleus);
//  vector<Chromosome>::iterator chriter;
//  BeadIterator beaditer;  
//  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
//    for(beaditer=chriter->begin(); beaditer!=chriter->end(); beaditer++) {
//      this->addBoundaryConstraint(beaditer->getID(), this->nucleusRadius, springConstant);
//    }
//  }
//}


void Model::addCenterConstraints(double springConstant /*=1*/) {
  assert(this->hasNucleus);
  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;  
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    for(beaditer=chriter->begin(); beaditer!=chriter->end(); beaditer++) {
      this->addCenterConstraint(beaditer->getID(), springConstant);
    }
  }
}


std::vector<double> Model::calculateScorePerConstraint(Chromosome& chr, uint startPos, uint endPos){
  
  std::vector<double> myScore(C_T_COUNT,0.0);

  vector<Constraint>::iterator it2;
  int chrIndex = moveChromosomeIndex(chr);
  const Bead *first = &chr[startPos];
  const Bead *last = &chr[endPos];
  for(uint pos = startPos; pos != endPos+1; pos++) {
    vector<Constraint> &beadConstraints = constraintsOfBead(chr, chrIndex, pos);
    for(it2 = beadConstraints.begin(); it2 != beadConstraints.end(); it2++) {
      if (bothBeadsInMove(*it2, chr, chrIndex, startPos, endPos, first, last)) {
        myScore[it2->getConstraintTypeID()] += it2->eval()/2;
      }
      else {
        myScore[it2->getConstraintTypeID()] += it2->eval();
      }
    }
   }
  
  return myScore;
}

double Model::getTotalBeadVolume() {
  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;
  double res = 0;
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    for(beaditer=chriter->begin(); beaditer!=chriter->end(); beaditer++) {
      res = util::mulAdd((4.0/3.0) * util::PI, pow(beaditer->getRadius(),3), res); // res += (4.0/3.0) * util::PI * pow(radius,3), with mulAdd as in Util.cpp
    }
  }
  return res;
}

double Model::getTotalGenomeLength() {
  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;
  double res = 0;
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    for(beaditer=chriter->begin(); beaditer!=chriter->end(); beaditer++) {
      res += beaditer->getBpSpan();
    }
  }
  return res;
}

void Model::rescaleBeadSizes(double occupancyFactor) {
  assert(this->hasNucleus);
  vector<Chromosome>::iterator chriter;
  BeadIterator beaditer;
  double genomeLength = this->getTotalGenomeLength();
  gridValid = false; // the radii change
  for(chriter = chromosomes.begin(); chriter != chromosomes.end(); chriter++) {
    for(beaditer=chriter->begin(); beaditer!=chriter->end(); beaditer++) {
      double newRadius = pow((occupancyFactor * (beaditer->getBpSpan()) / (genomeLength)),1/3.0) * (this->nucleusRadius);
      beaditer->setRadius(newRadius);
    }
  }
}

double Model::getNuclearOccupancy() {
  assert(this->hasNucleus);
  double nuclearVolume = (4.0/3.0) * util::PI * pow(this->nucleusRadius,3);
  return this->getTotalBeadVolume() / nuclearVolume;
}


// Is every interaction given exactly twice (in either direction)? Each pair is counted in a map, instead
// of counting each pair in the whole vector as before (which took most of the time to read large GTrack files).
bool Model::interactionSpecifiedSymmetricly(std::vector<std::pair<std::string,std::string> > &interactionVector) {
  std::map<std::pair<std::string,std::string>, int> counts;
  for(std::vector<std::pair<std::string,std::string> >::iterator it = interactionVector.begin(); it != interactionVector.end(); it++) {
    if(it->first < it->second) {
      counts[*it]++;
    }
    else {
      counts[make_pair(it->second, it->first)]++;
    }
  }
  for(std::map<std::pair<std::string,std::string>, int>::iterator it = counts.begin(); it != counts.end(); it++) {
    if (it->second != 2) {
      return false;
    }
  }
  return true;
}

bool Model::interactionWeightsSpecifiedSymmetricly(std::map<idPair,double> &interactionWithWeight) {
  idPair newPair;
  for(std::map<idPair,double>::iterator it = interactionWithWeight.begin(); it != interactionWithWeight.end(); it++) {
    newPair = make_pair(it->first.second,it->first.first);
    if(interactionWithWeight.find(newPair) == interactionWithWeight.end()) {
      return false;
    }
    else {
      if(abs(interactionWithWeight[newPair] - it->second) > 0.000001) {
	return false;
      }
    }
  }
  return true;
}
