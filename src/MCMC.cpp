#include "MCMC.h"


MCMC::MCMC(Model& mod): model(mod) { }
	   
bool MCMC::doMetropolisHastingsStep(double T /*=1*/, uint maxAttempts /*=10000*/) {
  std::unique_ptr<Move> proposed;
  for(uint i=0; i != maxAttempts; i++) {
    // Each failed proposal (all proposed moves clash) counts as one attempt. (Earlier versions caught the
    // util::MoveException thrown by proposeMove; tryProposeMove does the same without the exception.)
    if(not model.tryProposeMove(proposed)) { // Idea: if this fails (no move proposed), we could set the proposed Move to the same (identity) move.
      continue;
    }
    Move &proposedMove = *proposed;
    double before = model.getPartialLossScore(proposedMove.chr, proposedMove.start, proposedMove.stop); // score before move
    Move oldCoords = model.accept(proposedMove); //, true);
    double after = model.getPartialLossScore(proposedMove.chr, proposedMove.start, proposedMove.stop); // score after move
    if(after > before) {
      double pAccept = exp((before-after)/T);
      bool accept = util::unif_real(0,1, model.randEngine) < pAccept;
      if(not accept) {
        Move tmp = model.accept(oldCoords); //, true); // roll back to previous coordinates.
      }
    }
    return true;
  }
  return false;
}

