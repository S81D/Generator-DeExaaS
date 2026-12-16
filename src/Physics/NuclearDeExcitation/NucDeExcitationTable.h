//____________________________________________________________________________
/*!

\class    genie::NucDeExcitationTable

\brief    Configurable table of the nucleon-hole states left behind by single
          nucleon knockout and of the gamma rays emitted when they decay.

          The table has three layers: hole state (shell) -> excited level ->
          decay mode. Each carries a probability conditional on the layer
          above it. Whatever is missing from unity in any layer is strength
          that emits no gamma ray.

          All numbers come from the configuration (NucDeExcitationTable.xml),
          so that event generation and event reweighting can share them.

\author   Steven Doran <doran \at fnal.gov>
          Fermi National Accelerator Laboratory

\ref      16O (configuration set O16-Empirical):
           M.Leuschner et al., Phys.Rev.C49,955(1994);
           K.Kobayashi et al., arXiv:nucl-ex/0604006

\created  December 16, 2026

\cpright  Copyright (c) 2003-2026, The GENIE Collaboration
          For the full text of the license visit http://copyright.genie-mc.org
*/
//____________________________________________________________________________

#ifndef _NUCLEAR_DEEXCITATION_TABLE_H_
#define _NUCLEAR_DEEXCITATION_TABLE_H_

#include <string>
#include <vector>

#include "Framework/Algorithm/Algorithm.h"

namespace genie {

class NucDeExcitationTable : public Algorithm {

public :

  // One way for a level to decay
  struct DecayMode {
    double prob;                  // probability, given the level
    std::vector<double> gammas;   // gamma-ray energies (GeV); may be empty
  };

  // Excited level populated by the decay of a hole state
  struct Level {
    double Ex;                    // excitation energy (GeV)
    double prob;                  // probability, given the hole state
    std::vector<DecayMode> modes;
  };

  // Hole state, i.e. the shell from which the nucleon was removed
  struct HoleState {
    std::string name;
    double prob;                  // probability, per nucleon knockout
    std::vector<Level> levels;    // empty if no gamma ray is ever emitted
  };

  NucDeExcitationTable();
  NucDeExcitationTable(std::string config);
 ~NucDeExcitationTable();

  void Configure( const Registry& config ) override;
  void Configure( std::string config ) override;

  // Hole states for knockout of a proton or a neutron
  const std::vector<HoleState>& HoleStates( int hit_nucleon_pdg ) const;

  // Sample the gamma rays emitted after knockout of the given nucleon.
  // Returns their energies in GeV (empty if there are none).
  std::vector<double> SelectGammas( int hit_nucleon_pdg ) const;

private:

  void LoadConfig();
  std::vector<HoleState> LoadHoleStates( const std::string& nucleon ) const;
  std::vector<Level>     LoadLevels( const std::string& table_name ) const;

  std::vector<HoleState> fProtonHoles;
  std::vector<HoleState> fNeutronHoles;
};

}      // genie namespace
#endif // _NUCLEAR_DEEXCITATION_TABLE_H_
