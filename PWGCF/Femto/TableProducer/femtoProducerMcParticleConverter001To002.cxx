// Copyright 2019-2025 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file femtoProducerMcParticleConverter001To002.cxx
/// \brief Task that converts FMcParticles_001 (with FMcMothers_001, FMcPartMoths_001 and FMcMotherLabels_001) to FMcParticles_002
/// In FMcParticles_002 the mother and the partonic mother are rows of the table itself. The rows of FMcParticles_001
/// are copied first and in order, so all labels pointing to them stay valid; the mothers and partonic mothers are
/// appended after them. Old data does not know the mother of a mother, so the appended mothers have no mother. The
/// appended mothers and partonic mothers get the mc collision of the first particle pointing to them (as in the
/// producer, where they get the mc collision of the particle they are created for). The partonic mothers only had a
/// pdg code.
/// NOTE: old data stored a mother separately even if the same generated particle was also stored as a labelled particle,
/// so such a particle has two rows in the converted table. Comparing the mothers of two particles works (they point to
/// the same appended row), but comparing a mother with the label of a reconstructed particle does not.
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#include "PWGCF/Femto/Core/dataTypes.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/runDataProcessing.h>

#include <cstdint>
#include <vector>

using namespace o2::analysis::femto;

struct FemtoProducerMcParticleConverter001To002 {

  o2::framework::Produces<o2::aod::FMcParticles_002> producedMcParticles;

  void processWithAncestry(o2::soa::Join<o2::aod::FMcParticles_001, o2::aod::FMcMotherLabels_001> const& mcParticles,
                           o2::aod::FMcMothers_001 const& mothers,
                           o2::aod::FMcPartMoths_001 const& partonicMothers)
  {
    const int64_t nParticles = mcParticles.size();
    const int64_t nMothers = mothers.size();

    // mc collision of the appended mothers and partonic mothers: the one of the first particle pointing to them
    std::vector<int64_t> motherCollision(nMothers, -1);
    std::vector<int64_t> partonicMotherCollision(partonicMothers.size(), -1);
    for (auto const& mcParticle : mcParticles) {
      if (mcParticle.legacyFMcMotherId() >= 0 && motherCollision.at(mcParticle.legacyFMcMotherId()) < 0) {
        motherCollision.at(mcParticle.legacyFMcMotherId()) = mcParticle.fMcColId();
      }
      if (mcParticle.legacyFMcPartMothId() >= 0 && partonicMotherCollision.at(mcParticle.legacyFMcPartMothId()) < 0) {
        partonicMotherCollision.at(mcParticle.legacyFMcPartMothId()) = mcParticle.fMcColId();
      }
    }

    for (auto const& mcParticle : mcParticles) {
      producedMcParticles(mcParticle.fMcColId(),
                          mcParticle.origin(),
                          mcParticle.pdgCode(),
                          mcParticle.signedPt(),
                          mcParticle.eta(),
                          mcParticle.phi(),
                          mcParticle.legacyFMcMotherId() >= 0 ? nParticles + mcParticle.legacyFMcMotherId() : -1,
                          mcParticle.legacyFMcPartMothId() >= 0 ? nParticles + nMothers + mcParticle.legacyFMcPartMothId() : -1);
    }
    for (auto const& mother : mothers) {
      producedMcParticles(motherCollision.at(mother.globalIndex() - mothers.offset()),
                          mother.origin(),
                          mother.pdgCode(),
                          mother.signedPt(),
                          mother.eta(),
                          mother.phi(),
                          -1,
                          -1);
    }
    for (auto const& partonicMother : partonicMothers) {
      producedMcParticles(partonicMotherCollision.at(partonicMother.globalIndex() - partonicMothers.offset()),
                          static_cast<datatypes::McOriginType>(modes::McOrigin::kNoMcParticle),
                          partonicMother.pdgCode(),
                          0.f,
                          0.f,
                          0.f,
                          -1,
                          -1);
    }
  }
  PROCESS_SWITCH(FemtoProducerMcParticleConverter001To002, processWithAncestry, "Convert FMcParticles_001 together with FMcMothers_001, FMcPartMoths_001 and FMcMotherLabels_001", true);

  // derived data produced without the ancestry tables
  void processWithoutAncestry(o2::aod::FMcParticles_001::iterator const& mcParticle)
  {
    producedMcParticles(mcParticle.fMcColId(),
                        mcParticle.origin(),
                        mcParticle.pdgCode(),
                        mcParticle.signedPt(),
                        mcParticle.eta(),
                        mcParticle.phi(),
                        -1,
                        -1);
  }
  PROCESS_SWITCH(FemtoProducerMcParticleConverter001To002, processWithoutAncestry, "Convert FMcParticles_001 without ancestry tables", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{o2::framework::adaptAnalysisTask<FemtoProducerMcParticleConverter001To002>(context)};
  return workflow;
}
