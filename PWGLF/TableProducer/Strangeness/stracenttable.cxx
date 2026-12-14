// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.
//
/// \file straCentTable.cxx
/// \brief Task to re-produce the strangeness centrality tables from the multiplicities stored in the derived data,
///        using the same MultModule as the central multCentTable.cxx task
///
/// \author ALICE
//

#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/Core/MetadataHelper.h"
#include "Common/Tools/Multiplicity/MultModule.h"

#include <CCDB/BasicCCDBManager.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

o2::common::core::MetadataHelper metadataInfo; // Metadata helper

struct straCentTable {
  Produces<aod::StraCents> strangeCents;
  Produces<aod::StraCentsRun2> strangeCentsRun2;

  Service<o2::ccdb::BasicCCDBManager> ccdb;
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "The CCDB endpoint url address"};

  // same configurables as the central multCentTable (vertex-Z eq., CCDB paths, reco pass, generator name, INEL>0 embedding)
  o2::common::multiplicity::standardConfigurables opts;
  o2::common::multiplicity::MultModule module;

  Configurable<bool> produceHistograms{"produceHistograms", false, {"Option to produce debug histograms"}};
  ConfigurableAxis binsPercentile{"binsPercentile", {VARIABLE_WIDTH, 0, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.011, 0.012, 0.013, 0.014, 0.015, 0.016, 0.017, 0.018, 0.019, 0.02, 0.021, 0.022, 0.023, 0.024, 0.025, 0.026, 0.027, 0.028, 0.029, 0.03, 0.031, 0.032, 0.033, 0.034, 0.035, 0.036, 0.037, 0.038, 0.039, 0.04, 0.041, 0.042, 0.043, 0.044, 0.045, 0.046, 0.047, 0.048, 0.049, 0.05, 0.051, 0.052, 0.053, 0.054, 0.055, 0.056, 0.057, 0.058, 0.059, 0.06, 0.061, 0.062, 0.063, 0.064, 0.065, 0.066, 0.067, 0.068, 0.069, 0.07, 0.071, 0.072, 0.073, 0.074, 0.075, 0.076, 0.077, 0.078, 0.079, 0.08, 0.081, 0.082, 0.083, 0.084, 0.085, 0.086, 0.087, 0.088, 0.089, 0.09, 0.091, 0.092, 0.093, 0.094, 0.095, 0.096, 0.097, 0.098, 0.099, 0.1, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.19, 0.2, 0.21, 0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28, 0.29, 0.3, 0.31, 0.32, 0.33, 0.34, 0.35, 0.36, 0.37, 0.38, 0.39, 0.4, 0.41, 0.42, 0.43, 0.44, 0.45, 0.46, 0.47, 0.48, 0.49, 0.5, 0.51, 0.52, 0.53, 0.54, 0.55, 0.56, 0.57, 0.58, 0.59, 0.6, 0.61, 0.62, 0.63, 0.64, 0.65, 0.66, 0.67, 0.68, 0.69, 0.7, 0.71, 0.72, 0.73, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79, 0.8, 0.81, 0.82, 0.83, 0.84, 0.85, 0.86, 0.87, 0.88, 0.89, 0.9, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.1, 3.2, 3.3, 3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.1, 4.2, 4.3, 4.4, 4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.1, 5.2, 5.3, 5.4, 5.5, 5.6, 5.7, 5.8, 5.9, 6.0, 6.1, 6.2, 6.3, 6.4, 6.5, 6.6, 6.7, 6.8, 6.9, 7.0, 7.1, 7.2, 7.3, 7.4, 7.5, 7.6, 7.7, 7.8, 7.9, 8.0, 8.1, 8.2, 8.3, 8.4, 8.5, 8.6, 8.7, 8.8, 8.9, 9.0, 9.1, 9.2, 9.3, 9.4, 9.5, 9.6, 9.7, 9.8, 9.9, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0, 21.0, 22.0, 23.0, 24.0, 25.0, 26.0, 27.0, 28.0, 29.0, 30.0, 31.0, 32.0, 33.0, 34.0, 35.0, 36.0, 37.0, 38.0, 39.0, 40.0, 41.0, 42.0, 43.0, 44.0, 45.0, 46.0, 47.0, 48.0, 49.0, 50.0, 51.0, 52.0, 53.0, 54.0, 55.0, 56.0, 57.0, 58.0, 59.0, 60.0, 61.0, 62.0, 63.0, 64.0, 65.0, 66.0, 67.0, 68.0, 69.0, 70.0, 71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0, 78.0, 79.0, 80.0, 81.0, 82.0, 83.0, 84.0, 85.0, 86.0, 87.0, 88.0, 89.0, 90.0, 91.0, 92.0, 93.0, 94.0, 95.0, 96.0, 97.0, 98.0, 99.0, 100.0}, "Binning of the percentile axis"};

  // Debug output
  HistogramRegistry histos{"Histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  void init(InitContext& initContext)
  {
    LOG(info) << "Initializing centrality table producer";

    if (metadataInfo.isFullyDefined() && !doprocessRun2 && !doprocessRun3) { // Check if the metadata is initialized (only if not forced from the workflow configuration)
      if (metadataInfo.isRun3()) {
        doprocessRun3.value = true;
      } else {
        doprocessRun2.value = true;
      }
    }

    if (doprocessRun2 == false && doprocessRun3 == false) {
      LOGF(fatal, "Neither processRun2 nor processRun3 nor processRun3Complete enabled. Please choose one.");
    }
    if (doprocessRun2 == true && doprocessRun3 == true) {
      LOGF(fatal, "Cannot enable processRun2 and processRun3 at the same time. Please choose one.");
    }

    ccdb->setURL(ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false); // don't fatal, please - exception is caught explicitly (as it should)

    module.init(metadataInfo, opts, initContext);

    // MultModule only loads the calibrations of enabled tables, but nobody subscribes to the individual
    // centrality tables in a derived data workflow: enable those stored in StraCents(Run2) explicitly
    using o2::common::multiplicity::tableIndex;
    std::vector<tableIndex> requiredTables;
    if (doprocessRun3) {
      requiredTables = {tableIndex::kCentFT0Ms, tableIndex::kCentFT0As, tableIndex::kCentFT0Cs, tableIndex::kCentFV0As,
                        tableIndex::kCentFT0CVariant1s, tableIndex::kCentFT0CVariant2s, tableIndex::kCentNGlobals};
    } else {
      requiredTables = {tableIndex::kCentRun2V0Ms, tableIndex::kCentRun2V0As, tableIndex::kCentRun2SPDTrks, tableIndex::kCentRun2SPDClss};
    }
    for (const auto& table : requiredTables) {
      module.internalOpts.mEnabledTables[table] = 1;
      LOGF(info, " -~> Centrality enabled in MultModule: %s, requested by straCentTable", o2::common::multiplicity::tableNames[table]);
    }

    if (produceHistograms) {
      histos.add("FT0M/Mult", "FT0M mult.", HistType::kTH1D, {{1000, 0, 5000, "FT0M mult."}});
      histos.add("FT0M/percentile", "FT0M percentile.", HistType::kTH1D, {{binsPercentile, "FT0M percentile"}});
      histos.add("FT0M/percentilevsPV", "percentile vs PV mult.", HistType::kTH2D, {{binsPercentile, "FT0M percentile"}, {100, 0, 100, "PV mult."}});
      histos.add("FT0M/MultvsPV", "FT0M mult. vs PV mult.", HistType::kTH2D, {{1000, 0, 5000, "FT0M mult."}, {100, 0, 100, "PV mult."}});

      histos.add("FT0A/Mult", "FT0A mult", HistType::kTH1D, {{1000, 0, 1000, "FT0A multiplicity"}});
      histos.add("FT0A/percentile", "FT0A percentile.", HistType::kTH1D, {{binsPercentile, "FT0A percentile"}});
      histos.add("FT0A/percentilevsPV", "percentile vs PV mult.", HistType::kTH2D, {{binsPercentile, "FT0A percentile"}, {100, 0, 100, "PV mult."}});
      histos.add("FT0A/MultvsPV", "FT0A mult. vs PV mult.", HistType::kTH2D, {{1000, 0, 5000, "FT0A mult."}, {100, 0, 100, "PV mult."}});

      histos.add("FT0C/Mult", "FT0C mult", HistType::kTH1D, {{1000, 0, 5000, "FT0C multiplicity"}});
      histos.add("FT0C/percentile", "FT0C percentile.", HistType::kTH1D, {{binsPercentile, "FT0C percentile"}});
      histos.add("FT0C/percentilevsPV", "percentile vs PV mult.", HistType::kTH2D, {{binsPercentile, "FT0C percentile"}, {100, 0, 100, "PV mult."}});
      histos.add("FT0C/MultvsPV", "FT0C mult. vs PV mult.", HistType::kTH2D, {{1000, 0, 5000, "FT0C mult."}, {100, 0, 100, "PV mult."}});

      histos.addClone("FT0M/", "sel8FT0M/");
      histos.addClone("FT0C/", "sel8FT0C/");
      histos.addClone("FT0A/", "sel8FT0A/");

      histos.print();
    }
  }

  void processRun2(soa::Join<aod::StraCollisions, aod::StraEvSelsRun2, aod::StraStamps> const& collisions)
  {
    for (auto const& collision : collisions) {
      // StraStamps provide the run number and timestamp that MultModule needs from the bc
      module.ConfigureCentralityRun2(ccdb, metadataInfo, collision);

      // all signals used for Run 2 centralities are stored in the derived data
      o2::common::multiplicity::multEntry mult;
      mult.posZ = collision.posZ();
      mult.multFV0A = collision.multFV0A();
      mult.multFV0C = collision.multFV0C();
      mult.multTracklets = collision.multTracklets();
      mult.spdClustersL0 = collision.spdClustersL0();
      mult.spdClustersL1 = collision.spdClustersL1();

      strangeCentsRun2(module.getCentralityRun2V0M(mult), module.getCentralityRun2V0A(mult),
                       module.getCentralityRun2SPDTracklets(mult), module.getCentralityRun2SPDClusters(mult));
    }
  }

  void processRun3(soa::Join<aod::StraCollisions, aod::StraEvSels, aod::StraStamps> const& collisions)
  {
    for (auto const& collision : collisions) {
      // StraStamps provide the run number and timestamp that MultModule needs from the bc
      // N.B.: vertex-Z calibration first, the centrality configuration relies on the run number it stores
      module.ConfigureVertexZRun3(ccdb, metadataInfo, collision);
      module.ConfigureCentralityRun3(ccdb, metadataInfo, collision);

      // raw multiplicities are stored in the derived data, the vertex-Z equalization is redone as in multCentTable
      float multZeqFV0A = module.equalizeVertexZ(module.hVtxZFV0A, collision.multFV0A(), collision.posZ());
      float multZeqFT0A = module.equalizeVertexZ(module.hVtxZFT0A, collision.multFT0A(), collision.posZ());
      float multZeqFT0C = module.equalizeVertexZ(module.hVtxZFT0C, collision.multFT0C(), collision.posZ());
      float multZeqNGlobal = module.equalizeVertexZGlobalTracks(collision.multNTracksGlobal(), collision.posZ());
      bool isInelGt0 = collision.multNTracksPVeta1() > 0;

      float centFT0M = module.getCentralityRun3(module.ft0mInfo, multZeqFT0A + multZeqFT0C, isInelGt0);
      float centFT0A = module.getCentralityRun3(module.ft0aInfo, multZeqFT0A, isInelGt0);
      float centFT0C = module.getCentralityRun3(module.ft0cInfo, multZeqFT0C, isInelGt0);
      float centFV0A = module.getCentralityRun3(module.fv0aInfo, multZeqFV0A, isInelGt0);
      float centFT0CVariant1 = module.getCentralityRun3(module.ft0cVariant1Info, multZeqFT0C, isInelGt0);
      float centFT0CVariant2 = module.getCentralityRun3(module.ft0cVariant2Info, multZeqFT0C, isInelGt0);
      float centMFT = 100.5f;        // missing mftNtracks in strangeness data model: module.getCentralityRun3(module.mftInfo, collision.mftNtracks(), isInelGt0);
      float centNGlobal = module.getCentralityRun3(module.nGlobalInfo, multZeqNGlobal, isInelGt0);
      float centNTPV = 100.5f;       // missing multNContribs in strangeness data model
      float centFT0MOuterA = 100.5f; // missing multFT0AOuter in strangeness data model
      // centFT0MOuterA = module.getCentralityRun3(module.ft0mOuterAInfo, collision.multFT0AOuter(), isInelGt0);

      strangeCents(centFT0M, centFT0MOuterA,
                   centFT0A, centFT0C, centFV0A, centFT0CVariant1, centFT0CVariant2,
                   centMFT, centNGlobal, centNTPV);

      if (produceHistograms.value) {
        histos.fill(HIST("FT0M/Mult"), multZeqFT0A + multZeqFT0C);
        histos.fill(HIST("FT0M/percentile"), centFT0M);
        histos.fill(HIST("FT0M/percentilevsPV"), centFT0M, collision.multNTracksPVeta1());
        histos.fill(HIST("FT0M/MultvsPV"), multZeqFT0A + multZeqFT0C, collision.multNTracksPVeta1());

        histos.fill(HIST("FT0A/Mult"), multZeqFT0A);
        histos.fill(HIST("FT0A/percentile"), centFT0A);
        histos.fill(HIST("FT0A/percentilevsPV"), centFT0A, collision.multNTracksPVeta1());
        histos.fill(HIST("FT0A/MultvsPV"), multZeqFT0A, collision.multNTracksPVeta1());

        histos.fill(HIST("FT0C/Mult"), multZeqFT0C);
        histos.fill(HIST("FT0C/percentile"), centFT0C);
        histos.fill(HIST("FT0C/percentilevsPV"), centFT0C, collision.multNTracksPVeta1());
        histos.fill(HIST("FT0C/MultvsPV"), multZeqFT0C, collision.multNTracksPVeta1());
        if (collision.sel8()) {
          histos.fill(HIST("sel8FT0M/Mult"), multZeqFT0A + multZeqFT0C);
          histos.fill(HIST("sel8FT0M/percentile"), centFT0M);
          histos.fill(HIST("sel8FT0M/percentilevsPV"), centFT0M, collision.multNTracksPVeta1());
          histos.fill(HIST("sel8FT0M/MultvsPV"), multZeqFT0A + multZeqFT0C, collision.multNTracksPVeta1());

          histos.fill(HIST("sel8FT0A/Mult"), multZeqFT0A);
          histos.fill(HIST("sel8FT0A/percentile"), centFT0A);
          histos.fill(HIST("sel8FT0A/percentilevsPV"), centFT0A, collision.multNTracksPVeta1());
          histos.fill(HIST("sel8FT0A/MultvsPV"), multZeqFT0A, collision.multNTracksPVeta1());

          histos.fill(HIST("sel8FT0C/Mult"), multZeqFT0C);
          histos.fill(HIST("sel8FT0C/percentile"), centFT0C);
          histos.fill(HIST("sel8FT0C/percentilevsPV"), centFT0C, collision.multNTracksPVeta1());
          histos.fill(HIST("sel8FT0C/MultvsPV"), multZeqFT0C, collision.multNTracksPVeta1());
        }
      }
    }
  }

  // Process switches
  PROCESS_SWITCH(straCentTable, processRun2, "Provide Run2 calibrated centrality/multiplicity percentiles tables", false);
  PROCESS_SWITCH(straCentTable, processRun3, "Provide Run3 calibrated centrality/multiplicity percentiles tables", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  metadataInfo.initMetadata(cfgc);
  return WorkflowSpec{adaptAnalysisTask<straCentTable>(cfgc)};
}
