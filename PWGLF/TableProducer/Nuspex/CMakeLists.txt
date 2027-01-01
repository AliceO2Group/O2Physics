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

o2physics_add_dpl_workflow(decay3bodybuilder
    SOURCES decay3bodybuilder.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::DCAFitter KFParticle::KFParticle O2::TOFBase O2::DetectorsVertexing O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(hyhefour-builder
    SOURCES hyhe4builder.cxx
    PUBLIC_LINK_LIBRARIES O2::DCAFitter O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(hypertriton-reco-task
    SOURCES hyperRecoTask.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::DCAFitter O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(tracked-hypertriton-reco-task
    SOURCES trackedHypertritonRecoTask.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::DCAFitter KFParticle::KFParticle O2::TOFBase O2::DetectorsVertexing O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(nuclei-three-body-builder
    SOURCES nucleiThreeBodyBuilder.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::DCAFitter O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(lnn-reco-task
    SOURCES lnnRecoTask.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::DCAFitter
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(nucleustreecreator
    SOURCES lfTreeCreatorNuclei.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(he3hadronfemto
    SOURCES he3HadronFemto.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(pi-hypertriton-femto
    SOURCES piHypertritonFemto.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::DCAFitter O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(nuclei-spectra
    SOURCES nucleiSpectra.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::DetectorsBase O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(deuteron-in-triggered-events
    SOURCES deuteronInTriggeredEvents.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2Physics::PWGJECore FastJet::FastJet FastJet::Contrib O2::DetectorsBase O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(spectra-derived
    SOURCES spectraDerivedMaker.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(threebodymcfinder
    SOURCES threebodymcfinder.cxx
    PUBLIC_LINK_LIBRARIES O2::DCAFitter O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(ebye-maker
    SOURCES ebyeMaker.cxx
    PUBLIC_LINK_LIBRARIES O2::DCAFitter O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(cluster-studies-tree-creator
    SOURCES LFTreeCreatorClusterStudies.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(pidtof-generic
    SOURCES pidTOFGeneric.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::TOFBase
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(hypernuclei-kf-reco-task
    SOURCES hypKfRecoTask.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore KFParticle::KFParticle
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(hypernuclei-kf-tree-creator
    SOURCES hypKfTreeCreator.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(tr-he-analysis
    SOURCES trHeAnalysis.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(reduced3body-creator
    SOURCES reduced3bodyCreator.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore KFParticle::KFParticle O2::TOFBase O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(nuclei-flow-trees
    SOURCES nucleiFlowTree.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::DetectorsBase O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(hyperkink-reco-task
    SOURCES hyperkinkRecoTask.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2::TOFBase
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(he3-lambda-analysis
    SOURCES he3LambdaAnalysis.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(nuclei-antineutron-cex
    SOURCES nucleiAntineutronCex.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(particle-composition-correction
    SOURCES particleCompositionCorrection.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2Physics::MLCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(photon-deuteron
    SOURCES photonDeuteron.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(coalescence-tree-producer
    SOURCES coalescenceTreeProducer.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(double-omega-tree-creator
    SOURCES doubleOmegaTreeCreator.cxx
    REUSE_FROM LfStrangenessPCH
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(double-omega-builder
    SOURCES doubleOmegaBuilder.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2Physics::EventFilteringUtils
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(double-omega-track-index-skim-creator
    SOURCES doubleOmegaTrackIndexSkimCreator.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore O2Physics::MLCore O2::DCAFitter
    COMPONENT_NAME Analysis)

o2physics_add_dpl_workflow(high-pt-track-producer
    SOURCES highPtTrackProducer.cxx
    PUBLIC_LINK_LIBRARIES O2Physics::AnalysisCore
    COMPONENT_NAME Analysis)
