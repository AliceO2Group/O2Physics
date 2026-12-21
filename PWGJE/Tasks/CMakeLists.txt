# Copyright 2019-2026 CERN and copyright holders of ALICE O2.
# See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
# All rights not expressly granted are reserved.
#
# This software is distributed under the terms of the GNU General Public
# License v3 (GPL Version 3), copied verbatim in the file "COPYING".
#
# In applying this license CERN does not waive the privileges and immunities
# granted to it by virtue of its status as an Intergovernmental Organization
# or submit itself to any jurisdiction.
add_library(JetSubstructureHFPCH OBJECT jetSubstructureHFPCH.cxx)
# The PCH compile is one of the heaviest translation units in the tree -- it
# instantiates the whole data model up front -- but add_library() does not put
# it in the 'analysis' job pool that o2physics_add_dpl_workflow() uses for the
# workflows. Left out, it runs unthrottled alongside the pooled compilations
# and defeats the per-job memory budget the pool exists to enforce.
set_property(TARGET JetSubstructureHFPCH PROPERTY JOB_POOL_COMPILE analysis)
target_link_libraries(JetSubstructureHFPCH
  PUBLIC O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore)
if(NOT DEFINED ENV{USE_RECC})
target_precompile_headers(JetSubstructureHFPCH PRIVATE
  [["PWGJE/DataModel/Jet.h"]]
  [["PWGJE/DataModel/JetSubstructure.h"]]
  [["PWGJE/DataModel/JetSubtraction.h"]]
  [["PWGJE/Tasks/jetSubstructureHF.h"]]
  <Framework/ASoA.h>
  <Framework/AnalysisTask.h>
  <Framework/ConfigContext.h>
  <Framework/DataProcessorSpec.h>
  <Framework/runDataProcessing.h>

  <vector>
  <memory>
)
endif()

add_library(JetSubstructureHFOutputPCH OBJECT jetSubstructureHFOutputPCH.cxx)
# The PCH compile is one of the heaviest translation units in the tree -- it
# instantiates the whole data model up front -- but add_library() does not put
# it in the 'analysis' job pool that o2physics_add_dpl_workflow() uses for the
# workflows. Left out, it runs unthrottled alongside the pooled compilations
# and defeats the per-job memory budget the pool exists to enforce.
set_property(TARGET JetSubstructureHFOutputPCH PROPERTY JOB_POOL_COMPILE analysis)
target_link_libraries(JetSubstructureHFOutputPCH
  PUBLIC O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore)
if(NOT DEFINED ENV{USE_RECC})
target_precompile_headers(JetSubstructureHFOutputPCH PRIVATE
  [["PWGHF/DataModel/DerivedTables.h"]]
  [["PWGJE/DataModel/Jet.h"]]
  [["PWGJE/DataModel/JetSubstructure.h"]]
  [["PWGJE/DataModel/JetSubtraction.h"]]
  [["PWGJE/Tasks/jetSubstructureHFOutput.h"]]
  <Framework/ASoA.h>
  <Framework/AnalysisTask.h>
  <Framework/ConfigContext.h>
  <Framework/DataProcessorSpec.h>
  <Framework/runDataProcessing.h>

  <vector>
)
endif()

o2physics_add_dpl_workflow(emc-cellmonitor
                    SOURCES emcCellMonitor.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::AnalysisCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(emc-clustermonitor
                    SOURCES emcClusterMonitor.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::AnalysisCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(emc-eventselection-qa
                    SOURCES emcEventSelectionQA.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2::DataFormatsCTP O2Physics::AnalysisCore O2Physics::AnalysisCCDB
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(emc-vertexselection-qa
                    SOURCES emcVertexSelectionQA.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::AnalysisCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(emcal-gamma-gamma-bc-wise
                    SOURCES emcalGammaGammaBcWise.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::AnalysisCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(emc-pi0-energyscale-calib
                    SOURCES emcalPi0EnergyScaleCalib.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::AnalysisCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(emc-tmmonitor
                    SOURCES emcTmMonitor.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::AnalysisCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(mc-generator-studies
                    SOURCES mcGeneratorStudies.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::AnalysisCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(photon-isolation-qa
                    SOURCES photonIsolationQA.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::AnalysisCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(hadron-photon-angular-correlation
                    SOURCES hadronPhotonAngularCorrelation.cxx
                    REUSE_FROM JetDataModelPCH
                    PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2Physics::PWGEMPhotonMesonCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(task-emc-extensive-mc-qa
                    SOURCES taskEmcExtensiveMcQa.cxx
                    PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2Physics::AnalysisCore O2Physics::EventFilteringUtils
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(hadron-photon-producer
                    SOURCES hadronPhotonProducer.cxx
                    REUSE_FROM JetDataModelPCH
                    PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore
                    COMPONENT_NAME Analysis)
o2physics_add_dpl_workflow(hadron-photon-correlation
										SOURCES hadronPhotonCorrelation.cxx
										REUSE_FROM JetDataModelPCH
										PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore
										COMPONENT_NAME Analysis)

if(FastJet_FOUND)
    o2physics_add_dpl_workflow(jet-background-analysis
                        SOURCES jetBackgroundAnalysis.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure
                        SOURCES jetSubstructure.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-output
                        SOURCES jetSubstructureOutput.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-d0
                        SOURCES jetSubstructureD0.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-dplus
                        SOURCES jetSubstructureDplus.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-ds
                        SOURCES jetSubstructureDs.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-dstar
                        SOURCES jetSubstructureDstar.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-lc
                        SOURCES jetSubstructureLc.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-b0
                        SOURCES jetSubstructureB0.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-bplus
                        SOURCES jetSubstructureBplus.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-xictoxipipi
                        SOURCES jetSubstructureXicToXiPiPi.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-dielectron
                        SOURCES jetSubstructureDielectron.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-d0-output
                        SOURCES jetSubstructureD0Output.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFOutputPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-dplus-output
                        SOURCES jetSubstructureDplusOutput.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFOutputPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-ds-output
                        SOURCES jetSubstructureDsOutput.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFOutputPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-dstar-output
                        SOURCES jetSubstructureDstarOutput.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFOutputPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-lc-output
                        SOURCES jetSubstructureLcOutput.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFOutputPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-b0-output
                        SOURCES jetSubstructureB0Output.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFOutputPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-bplus-output
                        SOURCES jetSubstructureBplusOutput.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFOutputPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-xictoxipipi-output
                        SOURCES jetSubstructureXicToXiPiPiOutput.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFOutputPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-substructure-dielectron-output
                        SOURCES jetSubstructureDielectronOutput.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        REUSE_FROM JetSubstructureHFOutputPCH
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-fragmentation
                        SOURCES jetFragmentation.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-v0-spectra
                        SOURCES v0JetSpectra.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-v0qa
                        SOURCES v0QA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(lf-jet-spectra
                        SOURCES lfJetSpectra.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-charged-qa
                        SOURCES jetFinderQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-outlier-qa
                        SOURCES jetOutlierQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-charged-v2
                        SOURCES jetChargedV2.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-d0-qa
                        SOURCES jetFinderD0QA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-dplus-qa
                        SOURCES jetFinderDplusQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-ds-qa
                        SOURCES jetFinderDsQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-dstar-qa
                        SOURCES jetFinderDstarQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-lc-qa
                        SOURCES jetFinderLcQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-b0-qa
                        SOURCES jetFinderB0QA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-bplus-qa
                        SOURCES jetFinderBplusQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-xictoxipipi-qa
                        SOURCES jetFinderXicToXiPiPiQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-dielectron-qa
                        SOURCES jetFinderDielectronQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-full-qa
                        SOURCES jetFinderFullQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-finder-v0-qa
                        SOURCES jetFinderV0QA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-spectra-charged
                        SOURCES jetSpectraCharged.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-spectra-charged-gen
                        SOURCES jetSpectraChargedGen.cxx
                        REUSE_FROM JetDataModelPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(charged-jet-hadron
                        SOURCES chargedJetHadron.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(trigger-correlations
                        SOURCES triggerCorrelations.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-trigger-charged-qa
                        SOURCES jetTriggerChargedQa.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-full-trigger-qa
                        SOURCES fullJetTriggerQATask.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-matching-qa
                        SOURCES jetMatchingQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-validation-qa
                        SOURCES jetValidationQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-tutorial
                        SOURCES jetTutorial.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-tutorial-skeleton
                        SOURCES jetTutorialSkeleton.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(track-jet-qa
                        SOURCES trackJetQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(track-efficiency
                        SOURCES trackEfficiency.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-hadron-recoil
                        SOURCES jetHadronRecoil.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(recoil-jets
                        SOURCES recoilJets.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-nsubjettiness
                        SOURCES nsubjettiness.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(phi-in-jets
                        SOURCES phiInJets.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(nuclei-in-jets
                        SOURCES nucleiInJets.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore O2Physics::EventFilteringUtils
                        O2Physics::AnalysisCCDB
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-taggerhf-qa
                        SOURCES jetTaggerHFQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-lund-reclustering
                        SOURCES jetLundReclustering.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore FastJet::FastJet FastJet::Contrib
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-lund-plane
                        SOURCES jetLundPlane.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore FastJet::FastJet FastJet::Contrib
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(hf-fragmentation-function
                        SOURCES hfFragmentationFunction.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(dq-fragmentation-function
                        SOURCES DqFragmentationFunction.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-planarflow
                        SOURCES jetPlanarFlow.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-ch-corr
                        SOURCES jetChCorr.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    foreach(variant IN ITEMS "" "-ewcs")
      o2physics_add_dpl_workflow(bjet-tree-creator${variant}
                          SOURCES bjetTreeCreator.cxx
                          REUSE_FROM JetSubstructureHFPCH
                          PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                          COMPONENT_NAME Analysis TARGETVARNAME bjetWorkflow)
      if(variant)
        target_compile_definitions(${bjetWorkflow} PRIVATE PWGJE_BJET_EWCS)
      endif()
    endforeach()
    o2physics_add_dpl_workflow(stat-prompt-photon
                        SOURCES statPromptPhoton.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(stat-prompt-photon-qa
                        SOURCES promptphotonQA.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(full-jet-spectra
                        SOURCES fullJetSpectra.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore O2Physics::EventFilteringUtils
                        O2Physics::AnalysisCCDB
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(neutral-meson-in-full-jets
                        SOURCES neutralMesonInFullJets.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore O2Physics::EventFilteringUtils
                        O2Physics::AnalysisCCDB
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(bjet-tagging-ml
                        SOURCES bjetTaggingML.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore O2Physics::MLCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-spectra-ese
                        SOURCES jetSpectraEseTask.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-drift
                        SOURCES jetDrift.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-cross-section-efficiency
                        SOURCES jetCrossSectionEfficiency.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2::DataFormatsITSMFT O2Physics::PWGJECore O2Physics::AnalysisCore O2Physics::AnalysisCCDB
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(gamma-jet-tree-producer
                        SOURCES gammaJetTreeProducer.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2::EMCALBase O2::EMCALCalib O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(dijet-finder-charged-qa
                        SOURCES dijetFinderQA.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(bjet-tagging-gnn
                        SOURCES bjetTaggingGnn.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore O2Physics::EventFilteringUtils
                        O2Physics::AnalysisCCDB
                        COMPONENT_NAME Analysis)
    foreach(variant IN ITEMS "" "-ewcs")
      o2physics_add_dpl_workflow(double-b-jet-gnn${variant}
                          SOURCES doubleBJetGnn.cxx
                          REUSE_FROM JetSubstructureHFPCH
                          PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore O2Physics::MLCore RapidJSON::RapidJSON OpenSSL::Crypto
                          COMPONENT_NAME Analysis TARGETVARNAME bjetWorkflow)
      if(variant)
        target_compile_definitions(${bjetWorkflow} PRIVATE PWGJE_BJET_EWCS)
      endif()
    endforeach()
    o2physics_add_dpl_workflow(jet-shape
                        SOURCES jetShape.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-formationtimereclustering
                        SOURCES jetFormationTimeReclustering.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-correlation-d0
                        SOURCES jetCorrelationD0.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-correlation-dmeson
                        SOURCES jetCorrelationDmeson.cxx
                        REUSE_FROM JetDataModelPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(hf-debug
                        SOURCES hfDebug.cxx
                        REUSE_FROM JetSubstructureHFOutputPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-debug
                        SOURCES jetDebug.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(substructure-debug
                        SOURCES substructureDebug.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-ds-spec-subs
                        SOURCES jetDsSpecSubs.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-d0-ang-substructure
                        SOURCES jetD0AngSubstructure.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(bjet-cent-mult
                        SOURCES bjetCentMult.cxx
                        REUSE_FROM JetSubstructureHFPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-hadrons-pid
                        SOURCES jetHadronsPid.cxx
                        REUSE_FROM JetDataModelPCH
                        PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2Physics::PWGJECore FastJet::FastJet FastJet::Contrib O2Physics::EventFilteringUtils
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-hf-ang-substructure
                        SOURCES jetHFAngularity.cxx
						REUSE_FROM JetDataModelPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(jet-upc-qa
                        SOURCES jetUpcQa.cxx
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore O2Physics::AnalysisCCDB O2Physics::EventFilteringUtils O2Physics::SGCutParHolder
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(embedding-qa
                        SOURCES embeddingQA.cxx
                        REUSE_FROM JetDataModelPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
    o2physics_add_dpl_workflow(baryon-pair-in-jets
                        SOURCES baryonPairInJets.cxx
                        REUSE_FROM JetDataModelPCH
                        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::PWGJECore O2Physics::AnalysisCore
                        COMPONENT_NAME Analysis)
endif()
