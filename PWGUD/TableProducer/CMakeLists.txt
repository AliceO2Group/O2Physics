# Copyright 2019-2020 CERN and copyright holders of ALICE O2.
# See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
# All rights not expressly granted are reserved.
#
# This software is distributed under the terms of the GNU General Public
# License v3 (GPL Version 3), copied verbatim in the file "COPYING".
#
# In applying this license CERN does not waive the privileges and immunities
# granted to it by virtue of its status as an Intergovernmental Organization
# or submit itself to any jurisdiction.

add_subdirectory(Converters)

o2physics_add_dpl_workflow(dg-cand-producer
                           SOURCES dgCandProducer.cxx
                           REUSE_FROM UDTablesPCH
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2Physics::DGCutparHolder  O2Physics::AnalysisCCDB O2Physics::EventFilteringUtils
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(sgcand-producer # o2-linter: disable=name/o2-workflow (Keep historical workflow name for backward compatibility)
                           SOURCES SGCandProducer.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2Physics::SGCutParHolder O2Physics::AnalysisCCDB O2Physics::FITCutParHolder
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(dgbccand-producer # o2-linter: disable=name/o2-workflow (Keep historical workflow name for backward compatibility)
                           SOURCES DGBCCandProducer.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2Physics::DGCutparHolder
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(upccand-producer # o2-linter: disable=name/o2-workflow (Keep historical workflow name for backward compatibility)
                           SOURCES UPCCandidateProducer.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2Physics::UPCCutparHolder
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(tau-event-table-producer
                           SOURCES tauEventTableProducer.cxx
                           REUSE_FROM UDTablesPCH
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(two-tracks-event-table-producer
                           SOURCES twoTracksEventTableProducer.cxx
                           REUSE_FROM UDTablesPCH
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(two-fwd-tracks-event-table-producer
                           SOURCES twoFwdTracksEventTableProducer.cxx
                           REUSE_FROM UDTablesPCH
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(fwd-track-propagation
                           SOURCES fwdTrackPropagation.cxx
                           REUSE_FROM UDTablesPCH
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2::GlobalTracking
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(udmcparticles-to-udtracks # o2-linter: disable=name/o2-workflow (Keep historical workflow name for backward compatibility)
                           SOURCES udMcParticles2udTracks.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(udmccollisions-to-udcollisions # o2-linter: disable=name/o2-workflow (Keep historical workflow name for backward compatibility)
                           SOURCES udMcCollisions2udCollisions.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(tau-three-prong-event-table-producer
                           SOURCES tauThreeProngEventTableProducer.cxx
                           REUSE_FROM UDTablesPCH
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(upc-cand-producer-muon
                           SOURCES upcCandProducerMuon.cxx
                           REUSE_FROM UDTablesPCH
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2Physics::UPCCutparHolder O2::GlobalTracking
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(true-gap-producer
                           SOURCES trueGapProducer.cxx
                           REUSE_FROM UDTablesPCH
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(upc-cand-producer-global-muon
        SOURCES upcCandProducerGlobalMuon.cxx
        REUSE_FROM UDTablesPCH
        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2Physics::UPCCutparHolder O2::GlobalTracking
        COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(upc-cand-producer-semi-fwd
        SOURCES upcCandProducerSemiFwd.cxx
        REUSE_FROM UDTablesPCH
        PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2Physics::UPCCutparHolder O2::GlobalTracking
        COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(upc-cand-producer-barrel
                           SOURCES upcCandProducerBarrel.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2::CCDB O2::DataFormatsParameters O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(upc-rof-skim-producer
                           SOURCES upcRofSkimProducer.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2::CCDB O2::DataFormatsParameters O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(upc-rof-pair-producer
                           SOURCES upcRofPairProducer.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2::CCDB O2::DataFormatsParameters O2::DataFormatsCalibration O2::DCAFitter O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(upc-rof-charm-producer
                           SOURCES upcRofCharmProducer.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2::CCDB O2::DataFormatsParameters O2::DataFormatsCalibration O2::DCAFitter O2::DetectorsBase O2::DetectorsVertexing O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(muon-efficiency-producer
                           SOURCES muonEfficiencyProducer.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2Physics::AnalysisCore O2::GlobalTracking
                           COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(lumi-producer
                           SOURCES lumiProducer.cxx
                           PUBLIC_LINK_LIBRARIES O2::Framework O2::CCDB O2::DataFormatsITSMFT O2::DataFormatsParameters O2Physics::AnalysisCore
                           COMPONENT_NAME Analysis)
