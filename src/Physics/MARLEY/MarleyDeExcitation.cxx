#include "Framework/Conventions/GBuild.h"
#ifdef __GENIE_MARLEY_ENABLED__

//____________________________________________________________________________
/*
 Copyright (c) 2003-2026, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org

 Steven Gardiner <gardiner \at fnal.gov>
 Fermi National Accelerator Laboratory

 Steven Doran <doran \at fnal.gov>: reads the INCL++ remnant hand-over
 (INCLNucleus::CascadeResult) of GENIE PR #596 in place of a GHEP -> HepMC3
 conversion of the whole event, December 2026
*/
//____________________________________________________________________________

// Standard library includes
#include <cmath>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>

// ROOT includes
#include <TDatabasePDG.h>
#include <TLorentzVector.h>
#include <TParticlePDG.h>

// GENIE includes
#include "Framework/Conventions/GMode.h"
#include "Framework/Conventions/Units.h"
#include "Framework/EventGen/EVGThreadException.h"
#include "Framework/GHEP/GHepFlags.h"
#include "Framework/GHEP/GHepParticle.h"
#include "Framework/GHEP/GHepRecord.h"
#include "Framework/GHEP/GHepStatus.h"
#include "Framework/Interaction/Interaction.h"
#include "Framework/Interaction/Target.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/ParticleData/PDGLibrary.h"
#include "Framework/ParticleData/PDGUtils.h"
#include "Physics/MARLEY/MarleyDeExcitation.h"
#include "Physics/MARLEY/MarleyInterface.h"
#include "Physics/NuclearState/INCLNucleus.h"

// HepMC3 includes
#include "HepMC3/FourVector.h"
#include "HepMC3/GenEvent.h"
#include "HepMC3/GenParticle.h"
#include "HepMC3/GenVertex.h"

// MARLEY includes
#include "marley/Error.hh"
#include "marley/MassTable.hh"
#include "marley/NucleusDecayer.hh"
#include "marley/hepmc3_utils.hh"
#include "marley/marley_utils.hh"

using namespace genie;

namespace {
  // Ground-state mass (MeV) of the bare nucleus with this PDG code, from
  // MARLEY's mass table: the atomic mass minus Z electron masses. This is the
  // mass NucleusDecayer subtracts from the residue mass to get E*.
  double MarleyNuclearMass( int pdg ) {
    const auto& mt = marley::MassTable::Instance();
    int Z = pdg::IonPdgCodeToZ( pdg );
    return mt.get_atomic_mass( pdg )
      - Z * mt.get_particle_mass( marley_utils::ELECTRON );
  }
}

//___________________________________________________________________________
MarleyDeExcitation::MarleyDeExcitation() :
  EventRecordVisitorI( "genie::MarleyDeExcitation" ), fMARLEY( nullptr )
{

}
//___________________________________________________________________________
MarleyDeExcitation::MarleyDeExcitation(string config) :
  EventRecordVisitorI( "genie::MarleyDeExcitation", config ), fMARLEY( nullptr )
{

}
//___________________________________________________________________________
MarleyDeExcitation::~MarleyDeExcitation()
{

}
//___________________________________________________________________________
void MarleyDeExcitation::ProcessEventRecord(GHepRecord* event) const
{
  // The cascade leaves its result in INCLNucleus (see genie::NuclearDeExciter)
  INCLNucleus* incl_nucleus = INCLNucleus::Instance();
  if ( !incl_nucleus->hasCascadeResult() ) {
    LOG( "MarleyDeEx", pINFO ) << "No remnant from the cascade in this event:"
      << " nothing to de-excite";
    return;
  }

  // Copy what is needed and clear the result now, so that a MARLEY error,
  // after which GENIE generates the event again, does not leave it behind
  const INCLNucleus::CascadeResult& cascade = incl_nucleus->getCascadeResult();
  const int remnant_index = cascade.remnantIndex;
  const int n_remnants = cascade.info.nRemnants;
  const int A = ( n_remnants > 0 ) ? cascade.info.ARem[0] : 0;
  const int Z = ( n_remnants > 0 ) ? cascade.info.ZRem[0] : 0;
  const int S = ( n_remnants > 0 ) ? cascade.info.SRem[0] : 0;
  incl_nucleus->clearCascadeResult();

  // remnantIndex < 0: the cascade itself broke the remnant up completely and
  // there is nothing to de-excite (as in genie::NuclearDeExciter)
  bool deexcited = true;
  if ( remnant_index >= 0 ) {
    deexcited = this->DeExciteRemnant( event, remnant_index, n_remnants,
      A, Z, S );
  }

  // As genie::NuclearDeExciter: the baryon-number check is not made for
  // hadron- and photon-nucleus events. Nor is it for a remnant left outside
  // the final state, which the check would count as missing.
  const GEvGenMode_t mode = event->EventGenerationMode();
  if ( mode == kGMdHadronNucleus || mode == kGMdPhotonNucleus ) return;
  if ( !deexcited ) {
    LOG( "MarleyDeEx", pWARN ) << "Baryon-number check skipped: the remnant"
      << " was not de-excited";
    return;
  }
  if ( !this->BaryonNumberConservation( event ) ) exit( 1 );
}
//___________________________________________________________________________
bool MarleyDeExcitation::DeExciteRemnant(GHepRecord* event, int remnant_index,
  int n_remnants, int A, int Z, int S) const
{
  GHepParticle* remnant = event->Particle( remnant_index );
  if ( !remnant || remnant->Status() != kIStPreDeExNuclearRemnant ) {
    LOG( "MarleyDeEx", pFATAL ) << "Entry " << remnant_index
      << " of the event record is not the remnant the cascade left";
    exit( 1 );
  }

  // Remnants MARLEY cannot take stay as the cascade left them. MARLEY has no
  // hypernuclei: it would read A and Z of a strange remnant and lose the
  // hyperon. These cases are to be revisited.
  std::string reason;
  if ( n_remnants != 1 ) {
    reason = "INCL++ left " + std::to_string( n_remnants ) + " remnants";
  }
  else if ( S != 0 ) {
    reason = "strange remnant (S = " + std::to_string( S ) + ")";
  }
  else if ( A < 2 || Z < 0 || Z > A ) {
    reason = "not a nucleus (A = " + std::to_string( A ) + ", Z = "
      + std::to_string( Z ) + ")";
  }
  if ( !reason.empty() ) {
    LOG( "MarleyDeEx", pWARN ) << "Remnant not de-excited: " << reason
      << ". Entry " << remnant_index << " stays as the cascade left it,"
      << " outside the final state";
    return false;
  }

  // The nucleus from A and Z: the remnant entry has kPdgHadronicBlob for a
  // nucleus that is missing from GENIE's PDG table
  const int rem_pdg = pdg::IonPdgCode( A, Z );

  // Copies: adding particles to the record may move its entries
  const TLorentzVector p4_rem = *remnant->P4();
  const TLorentzVector x4_rem = *remnant->X4();

  // The remnant with its own 4-momentum (MeV), as the HepMC3 conversion of
  // the event gives it to MARLEY in DeExaaS. NucleusDecayer takes
  // E* = M - M_gs(MARLEY) from the invariant mass M, so the products carry
  // exactly the energy and momentum of the remnant.
  const double to_MeV = units::GeV / units::MeV;
  const HepMC3::FourVector mom4_rem( p4_rem.Px() * to_MeV,
    p4_rem.Py() * to_MeV, p4_rem.Pz() * to_MeV, p4_rem.E() * to_MeV );
  const double Ex = mom4_rem.m() - MarleyNuclearMass( rem_pdg );

  // At or below MARLEY's ground state there is nothing to de-excite. MARLEY
  // would refuse such a remnant (a "partially de-excited" one) and GENIE
  // would generate the event again; it goes to the final state as it is.
  if ( Ex <= 0. ) {
    LOG( "MarleyDeEx", pNOTICE ) << "Remnant " << rem_pdg << " at E* = " << Ex
      << " MeV from MARLEY's ground state: not de-excited, final state as it is";
    this->AddToPdgLibrary( rem_pdg );
    event->AddParticle( rem_pdg, kIStStableFinalState, remnant_index,
      -1, -1, -1, p4_rem, x4_rem );
    return true;
  }

  // A one-particle HepMC3 event. Without "MARLEY" among the tools of its run
  // info, NucleusDecayer treats the remnant as one made by an external code:
  // it takes E* from the mass and samples J^pi from the level density. The
  // remnant needs a production vertex: MARLEY times its decays from it.
  HepMC3::GenEvent marley_event( HepMC3::Units::MEV, HepMC3::Units::CM );
  auto residue = std::make_shared< HepMC3::GenParticle >( mom4_rem, rem_pdg,
    marley_hepmc3::NUHEPMC_UNDECAYED_RESIDUE_STATUS );
  auto production_vertex = std::make_shared< HepMC3::GenVertex >();
  production_vertex->set_status( marley_hepmc3::NUHEPMC_PRIMARY_VERTEX );
  production_vertex->add_particle_out( residue );
  marley_event.add_vertex( production_vertex );

  try {
    marley::NucleusDecayer decayer;
    decayer.process_event( marley_event, *fMARLEY->GetMarleyGenerator() );
  }
  // If MARLEY runs into a problem, turn its exception into a GENIE
  // EVGThreadException that makes GENIE generate the event again (as in the
  // DeExaaS interface)
  catch ( const marley::Error& err ) {
    LOG( "MarleyDeEx", pWARN ) << "MARLEY error for remnant " << rem_pdg
      << " at E* = " << Ex << " MeV: " << err.what()
      << ". The event is generated again";
    event->EventFlags()->SetBitNumber( kDecayErr, true );
    genie::exceptions::EVGThreadException exception;
    exception.SetReason( err.what() );
    exception.SwitchOnStepBack();
    exception.SetReturnStep( 0 );
    throw exception;
  }

  // MARLEY emitted nothing (E* at or below its 1 keV continuum cut-off): the
  // remnant goes to the final state as it is. (DeExaaS would leave it with
  // its pre-de-excitation status, outside the final state.)
  if ( !residue->end_vertex() ) {
    LOG( "MarleyDeEx", pINFO ) << "MARLEY: nothing emitted by the remnant "
      << rem_pdg << " (E* = " << Ex << " MeV) at entry " << remnant_index
      << ": final state as it is";
    this->AddToPdgLibrary( rem_pdg );
    event->AddParticle( rem_pdg, kIStStableFinalState, remnant_index,
      -1, -1, -1, p4_rem, x4_rem );
    return true;
  }

  // NucleusDecayer restores the unit the event came with (MeV); check it
  // rather than assume it
  const double to_GeV = ( marley_event.momentum_unit() == HepMC3::Units::MEV )
    ? units::MeV / units::GeV : 1.;

  // Every particle of the decay tree goes in the record, in MARLEY's order,
  // which lists a nucleus before what it emits. Each is a daughter of the
  // nucleus that emitted it, found through the HepMC3 particle id.
  std::map< int, int > record_index;
  record_index[ residue->id() ] = remnant_index;
  int n_final = 0, n_intermediate = 0;
  for ( const auto& particle : marley_event.particles() ) {
    if ( particle == residue ) continue;

    const int mother = record_index.at(
      particle->production_vertex()->particles_in().front()->id() );

    // The status as in DeExaaS (NuHepMC 1: final state, 28: intermediate
    // nucleus), except that a particle that did not decay further is final
    // state whatever its NuHepMC status: MARLEY leaves status 28 on the last
    // nucleus of a cascade that ends in the continuum.
    GHepStatus_t status = kIStStableFinalState;
    if ( particle->end_vertex() ) {
      if ( particle->status()
        != marley_hepmc3::NUHEPMC_INTERMEDIATE_RESIDUE_STATUS )
      {
        LOG( "MarleyDeEx", pFATAL ) << "MARLEY particle " << particle->pid()
          << " decayed but has NuHepMC status " << particle->status();
        exit( 1 );
      }
      status = kIStIntermediateDeExNuclearRemnant;
    }

    this->AddToPdgLibrary( particle->pid() );
    const HepMC3::FourVector& mom4 = particle->momentum();
    TLorentzVector p4( mom4.px() * to_GeV, mom4.py() * to_GeV,
      mom4.pz() * to_GeV, mom4.e() * to_GeV );
    // the position of the mother, as in DeExaaS
    TLorentzVector x4 = *event->Particle( mother )->X4();
    event->AddParticle( particle->pid(), status, mother, -1, -1, -1, p4, x4 );

    // GHepRecord keeps daughter lists compact by moving entries. MARLEY adds
    // the two products of each decay together, so nothing should move: check
    // it, since the mother indices rely on it.
    const int index = event->GetEntries() - 1;
    GHepParticle* added = event->Particle( index );
    if ( added->Pdg() != particle->pid() || added->FirstMother() != mother ) {
      LOG( "MarleyDeEx", pFATAL ) << "Entries of the event record moved while"
        << " the de-excitation products were added";
      exit( 1 );
    }
    record_index[ particle->id() ] = index;
    if ( status == kIStStableFinalState ) ++n_final;
    else ++n_intermediate;
  }

  LOG( "MarleyDeEx", pINFO ) << "MARLEY: " << n_final << " particle(s) and "
    << n_intermediate << " intermediate nuclei from the de-excitation of the"
    << " remnant " << rem_pdg << " (E* = " << Ex << " MeV) at entry "
    << remnant_index;
  return true;
}
//___________________________________________________________________________
void MarleyDeExcitation::AddToPdgLibrary(int pdg) const
{
  PDGLibrary* pdg_library = PDGLibrary::Instance();
  if ( pdg_library->Find( pdg, false ) ) return;
  if ( !pdg::IsIon( pdg ) ) {
    LOG( "MarleyDeEx", pFATAL ) << "MARLEY gave a particle that is not in"
      << " GENIE's PDG table: " << pdg;
    exit( 1 );
  }
  // A nucleus missing from GENIE's table: add it, with its mass from MARLEY's
  // table (TParticlePDG charge in units of |e|/3)
  int Z = pdg::IonPdgCodeToZ( pdg );
  int A = pdg::IonPdgCodeToA( pdg );
  double mass = MarleyNuclearMass( pdg ) * units::MeV / units::GeV;
  std::string name = "Ion_Z" + std::to_string( Z ) + "_A" + std::to_string( A );
  pdg_library->DBase()->AddParticle( name.c_str(), name.c_str(), mass, true,
    0., 3.*Z, "Ion", pdg );
  LOG( "MarleyDeEx", pNOTICE ) << "Added " << name << " (" << pdg
    << ", mass " << mass << " GeV) to the PDG library";
}
//___________________________________________________________________________
bool MarleyDeExcitation::BaryonNumberConservation(GHepRecord* evrec) const
{
  // Copy of genie::NuclearDeExciter::BaryonNumberConservation (PR #596)
  int final_C = 0, final_A = 0;
  Target* tgt = evrec->Summary()->InitStatePtr()->TgtPtr();
  // GHepParticle::Charge() is in |e|/3 (TParticlePDG convention), Target::Charge() in +e
  int initial_C = evrec->Probe()->Charge()/3. + tgt->Charge();
  int target_A = tgt->A();
  TObjArrayIter piter( evrec );
  GHepParticle* p = nullptr;
  while ( ( p = (GHepParticle*) piter.Next() ) ) {
    if ( p->Status() == kIStStableFinalState
      || p->Status() == kIStFinalStateNuclearRemnant )
    {
      std::string particle_class = std::string(
        PDGLibrary::Instance()->Find( p->Pdg() )->ParticleClass() );
      if ( pdg::IsNeutronOrProton( p->Pdg() ) ) {
        final_A++;
      }
      else if ( pdg::IsBaryonResonance( p->Pdg() ) ) {
        final_A++;
      }
      else if ( particle_class.find( "Baryon" ) != std::string::npos ) {
        if ( p->Pdg() < 0 ) final_A--;
        else final_A++;
      }
      else if ( pdg::IsIon( p->Pdg() ) ) {
        final_A += p->A();
      }
      final_C += p->Charge()/3;
    }
  }
  if ( initial_C != final_C || target_A != final_A ) {
    evrec->Print( std::cout );
    LOG( "MarleyDeEx", pFATAL ) << "Violating charge number and baryon number!";
    LOG( "MarleyDeEx", pFATAL ) << "Initial state charge and A: " << initial_C
      << " " << target_A;
    LOG( "MarleyDeEx", pFATAL ) << "Final state charge and A: " << final_C
      << " " << final_A;
    return false;
  }
  return true;
}
//___________________________________________________________________________
void MarleyDeExcitation::Configure(const Registry & config)
{
  Algorithm::Configure( config );
  this->LoadConfig();
}
//___________________________________________________________________________
void MarleyDeExcitation::Configure(string config)
{
  Algorithm::Configure( config );
  this->LoadConfig();
}
//___________________________________________________________________________
void MarleyDeExcitation::LoadConfig(void)
{
  fMARLEY = dynamic_cast< const MarleyInterface* >( this->SubAlg( "MarleyAlg" ) );
  if ( !fMARLEY ) {
    LOG( "MarleyDeEx", pFATAL ) << "MarleyAlg must be a genie::MarleyInterface";
    exit( 1 );
  }
  LOG( "MarleyDeEx", pNOTICE ) << "De-excitation of every INCL++ remnant with"
    << " MARLEY (no other de-excitation code)";
}
//___________________________________________________________________________

#endif // __GENIE_MARLEY_ENABLED__
