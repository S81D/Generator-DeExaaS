//____________________________________________________________________________
/*
 Copyright (c) 2003-2026, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org

 Steven Doran <doran \at fnal.gov>
 Fermi National Accelerator Laboratory
*/
//____________________________________________________________________________

#include <cstdlib>

#include <TMatrixD.h>

#include "Framework/Conventions/Units.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/Numerical/RandomGen.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Physics/NuclearDeExcitation/NucDeExcitationTable.h"

using namespace genie;

namespace {

  // Allowed excess over unity when summing probabilities read from the
  // configuration (rounding only)
  const double kProbTolerance = 1e-6;

  // Columns of a decay table. Further columns hold more gamma-ray energies.
  enum { kColEx = 0, kColLevelProb, kColModeProb, kColFirstGamma };

  // Select an entry from a list of objects with a "prob" member. Returns -1
  // if the probabilities do not add up to one and none of them is selected.
  // No random number is used when the outcome is certain.
  template<class T> int Select( const std::vector<T>& entries )
  {
    if ( entries.size() == 1 && entries.front().prob == 1. ) return 0;

    double r = RandomGen::Instance()->RndDec().Rndm();
    double prob_sum = 0.;
    for ( size_t i = 0; i < entries.size(); ++i ) {
      prob_sum += entries[i].prob;
      if ( r < prob_sum ) return i;
    }
    return -1;
  }

  // Stop if the probabilities of a list of entries are not valid
  template<class T> void CheckProbs( const std::vector<T>& entries,
    const std::string& what )
  {
    double prob_sum = 0.;
    bool ok = true;
    for ( const T& entry : entries ) {
      if ( !(entry.prob >= 0. && entry.prob <= 1.) ) ok = false;
      prob_sum += entry.prob;
    }
    if ( prob_sum > 1. + kProbTolerance ) ok = false;
    if ( !ok ) {
      LOG("NucDeEx", pFATAL) << "Invalid probabilities for " << what
        << " (sum = " << prob_sum << ")";
      exit(78);
    }
  }

}

//___________________________________________________________________________
NucDeExcitationTable::NucDeExcitationTable() :
Algorithm("genie::NucDeExcitationTable")
{

}
//___________________________________________________________________________
NucDeExcitationTable::NucDeExcitationTable(std::string config) :
Algorithm("genie::NucDeExcitationTable", config)
{

}
//___________________________________________________________________________
NucDeExcitationTable::~NucDeExcitationTable()
{

}
//___________________________________________________________________________
const std::vector<NucDeExcitationTable::HoleState>&
  NucDeExcitationTable::HoleStates( int hit_nucleon_pdg ) const
{
  return ( hit_nucleon_pdg == kPdgProton ) ? fProtonHoles : fNeutronHoles;
}
//___________________________________________________________________________
std::vector<double> NucDeExcitationTable::SelectGammas(
  int hit_nucleon_pdg ) const
{
  const std::vector<double> no_gammas;

  // Hole state
  const std::vector<HoleState>& holes = this->HoleStates( hit_nucleon_pdg );
  int ihole = Select( holes );
  if ( ihole < 0 ) {
    LOG("NucDeEx", pNOTICE) << "Knockout not attributed to any of the"
      << " tabulated hole states. No gamma ray is emitted.";
    return no_gammas;
  }
  const HoleState& hole = holes[ ihole ];
  LOG("NucDeEx", pNOTICE) << "Hit nucleon left a " << hole.name << " hole";
  if ( hole.levels.empty() ) return no_gammas;

  // Level populated by that hole state
  int ilevel = Select( hole.levels );
  if ( ilevel < 0 ) return no_gammas;
  const Level& level = hole.levels[ ilevel ];
  LOG("NucDeEx", pNOTICE) << "Selected level at Ex = "
    << level.Ex / units::MeV << " MeV";

  // Decay mode of that level
  int imode = Select( level.modes );
  if ( imode < 0 ) return no_gammas;
  return level.modes[ imode ].gammas;
}
//___________________________________________________________________________
void NucDeExcitationTable::Configure( const Registry& config )
{
  Algorithm::Configure( config );
  this->LoadConfig();
}
//___________________________________________________________________________
void NucDeExcitationTable::Configure( std::string config )
{
  Algorithm::Configure( config );
  this->LoadConfig();
}
//___________________________________________________________________________
void NucDeExcitationTable::LoadConfig()
{
  fProtonHoles  = this->LoadHoleStates( "Proton"  );
  fNeutronHoles = this->LoadHoleStates( "Neutron" );
}
//___________________________________________________________________________
std::vector<NucDeExcitationTable::HoleState>
  NucDeExcitationTable::LoadHoleStates( const std::string& nucleon ) const
{
  std::vector<std::string> names, tables;
  std::vector<double> probs;
  this->GetParamVect( nucleon + "-HoleStates",  names  );
  this->GetParamVect( nucleon + "-HoleProbs",   probs  );
  this->GetParamVect( nucleon + "-DecayTables", tables );

  if ( names.size() != probs.size() || names.size() != tables.size() ) {
    LOG("NucDeEx", pFATAL) << nucleon << "-HoleStates, -HoleProbs and"
      << " -DecayTables must have the same number of entries";
    exit(78);
  }

  std::vector<HoleState> holes;
  for ( size_t i = 0; i < names.size(); ++i ) {
    HoleState hole;
    hole.name = names[i];
    hole.prob = probs[i];
    if ( tables[i] != "none" ) hole.levels = this->LoadLevels( tables[i] );
    holes.push_back( hole );
  }
  CheckProbs( holes, nucleon + " hole states" );
  return holes;
}
//___________________________________________________________________________
std::vector<NucDeExcitationTable::Level> NucDeExcitationTable::LoadLevels(
  const std::string& table_name ) const
{
  TMatrixD table;
  this->GetParamMat( "DecayTable-" + table_name, table );

  if ( table.GetNcols() <= kColFirstGamma ) {
    LOG("NucDeEx", pFATAL) << "DecayTable-" << table_name << " needs at least "
      << kColFirstGamma + 1 << " columns";
    exit(78);
  }

  // Each row is one decay mode. Consecutive rows with the same excitation
  // energy belong to the same level.
  std::vector<Level> levels;
  for ( int row = 0; row < table.GetNrows(); ++row ) {

    double Ex         = table( row, kColEx );
    double level_prob = table( row, kColLevelProb );

    if ( levels.empty() || levels.back().Ex != Ex ) {
      Level level;
      level.Ex   = Ex;
      level.prob = level_prob;
      levels.push_back( level );
    }
    else if ( levels.back().prob != level_prob ) {
      LOG("NucDeEx", pFATAL) << "DecayTable-" << table_name << " gives two"
        << " probabilities for the level at " << Ex / units::MeV << " MeV";
      exit(78);
    }

    DecayMode mode;
    mode.prob = table( row, kColModeProb );
    for ( int col = kColFirstGamma; col < table.GetNcols(); ++col ) {
      if ( table( row, col ) > 0. ) mode.gammas.push_back( table(row, col) );
    }
    levels.back().modes.push_back( mode );
  }

  CheckProbs( levels, "the levels of DecayTable-" + table_name );
  for ( const Level& level : levels ) {
    CheckProbs( level.modes, "the decay modes of DecayTable-" + table_name );
  }
  return levels;
}
//___________________________________________________________________________
