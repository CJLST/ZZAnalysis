####
# Steering file for ZZ analysis starting from nanoAODs.
# Example for customization and running: test/runLocal.py
####

from __future__ import print_function
import os
from PhysicsTools.NanoAODTools.postprocessing.framework.eventloop import Module
from PhysicsTools.NanoAODTools.postprocessing.framework.datamodel import Collection

from ZZAnalysis.NanoAnalysis.tools import setConf, getConf, insertBefore, insertAfter
from ZZAnalysis.NanoAnalysis.getEleBDTCut import *
from ZZAnalysis.NanoAnalysis.triggerAndSkim import * # Trigger requirements are defined here
from ZZAnalysis.NanoAnalysis.lepFiller import *
from ZZAnalysis.NanoAnalysis.jetFiller import *
from ZZAnalysis.NanoAnalysis.ZZFiller import *
from ZZAnalysis.NanoAnalysis.ZZExtraFiller import *
from ZZAnalysis.NanoAnalysis.modules.jetIdProducer import getJetIdProducer

### Get processing customizations, if defined in the including .py; use defaults otherwise
DEBUG = getConf("DEBUG", False)
SAMPLENAME = getConf("SAMPLENAME", "test")
LEPTON_SETUP = getConf("LEPTON_SETUP", 2018)
DATA_TAG = getConf("DATA_TAG", "" ) # used to distinguish different subperiods/reprocessings.
                                    # Specific values currently recognized (other values->use defaults for era)
                                    # "UL" (used by muonScaleResProducer_Rochester, getEleBDTCut, jetJERC)
                                    # "ULAPV", (used by LeptonSFHelper, jetJERC, jetVMAP)
                                    # "pre_EE", "pre_BPix" (used by LeptonSFHelper, eleScaleResProducer, muonScaleResProducer, puWeightProducer, jetJERC, jetVMAP)
                                    # "2022E", "2022F", "2022G" (used by jetJERC)
NANOVERSION = getConf("NANOVERSION", 12)
if LEPTON_SETUP not in [2016, 2017, 2018, 2022, 2023, 2024, 2025] :
    print("Invalid LEPTON_SETUP", LEPTON_SETUP)
    exit(1)
IsMC = getConf("IsMC", True)
PD = getConf("PD", "")
XSEC = getConf("XSEC", 1.)
SYNCMODE = getConf("SYNCMODE", False) # fake smearing in Run2 correction modules, for synchronization purposes. No longer needed for Run3 modules.
runMELA = getConf("runMELA", True)
bestCandByMELA = getConf("bestCandByMELA", False) # requires also runMELA=True
TRIGPASSTHROUGH = getConf("TRIGPASSTHROUGH", False) # Do not filter events that do not pass triggers (HLT_passZZ4l records if they did)
PROCESS_CR = getConf("PROCESS_CR", False) # fill control regions
PROCESS_ZL = getConf("PROCESS_ZL", False) # fill ZL control region
APPLYMUCORR = getConf("APPLYMUCORR", True) # apply muon momentum scale/resolution corrections
APPLYELECORR = getConf("APPLYELECORR", True) # apply electron momentum scale/resolution corrections
APPLYJETCORR = getConf("APPLYJETCORR", True) # apply jet corrections
MUON_ID_BYMVA = getConf("MUON_ID_BYMVA", False) # if false - standard selection for muons ; if true - new WP (Muon_mvalowPt > -0.6, sip < 8, no iso)
# ggH NNLOPS weight
APPLY_QCD_GGF_UNCERT = getConf("APPLY_QCD_GGF_UNCERT", False)
# K factors for ggZZ (and old NLO ggH samples) 0:None; 1: NNLO/LO; 2: NNLO/NLO
APPLY_K_NNLOQCD_ZZGG = getConf("APPLY_K_NNLOQCD_ZZGG", 0)
# K factors for qqZZ
APPLY_K_NNLOQCD_NLOEW_ZZQQB = getConf("APPLY_K_NNLOQCD_NLOEW_ZZQQB", False)
if getConf("APPLY_K_NNLOQCD_ZZQQB") or getConf("APPLY_K_NNLOEW_ZZQQB"): 
   print("ERROR: flags 'APPLY_K_NNLOQCD_ZZQQB' and 'APPLY_K_NNLOEW_ZZQQB' no longer supported")
   print("Please use the new all-encompassing flag 'APPLY_K_NNLOQCD_NLOEW_ZZQQB'")
   exit(1)
# Add separate tree with gen info for all events

IsSIGNAL = getConf("IsSIGNAL", False)
if not IsMC and IsSIGNAL:
   print("ERROR: IsSIGNAL flag is invalid for IsMC==True")
   exit(1)
ADD_ALLEVENTS = getConf("ADD_ALLEVENTS", IsSIGNAL) # if true, add a separate tree with gen-level variables for all events (not just those passing the candidate selection); by default, this is done for signal samples

# Add LHE angles and probabilities. This is in general the case whenever ADD_ALLEVENTS is true (ie for signals)
# This is also necessary when qqZZ and ggZZ k-factors have to be computed since they are parametrized as a function of LHE-level angles and 4l mass.
ADD_LHE_PROB = getConf("ADD_LHE_PROB", ADD_ALLEVENTS or APPLY_K_NNLOQCD_NLOEW_ZZQQB or APPLY_K_NNLOQCD_ZZGG!=0)
JES_SPLITTING = getConf("JES_SPLITTING", True) # Whether to split JES variations into 11 components (if false, only up/down variations are produced, by summing all components in quadrature)
COMPUTE_JET_VARIATIONS_MELA = getConf("COMPUTE_JET_VARIATIONS_MELA", False) # Compute MELA probabilities for JES/JER shifted jets

FILTER_EVENTS = getConf("FILTER_EVENTS", 'Cands') # Filter to be applied on events. Currently supported:
                                                  # 'Cands' = any event with a SR or CR candidate (default)
                                                  # 'Z' = any event with a good Z candidate (passing the analysis Z selection criteria)
                                                  # '3L_20_10' = any event with  with 3 good leptons, pt1>20, pt2>10 (useful for trigger studies)
                                                  # 'NoFilter' = no additional filtering (besides trigger, PV filter)

CANDSTOSTORE = getConf("CANDSTOSTORE", 'BestCandOnly') # which candidates should be stored in the ZZCand collection:
                                                  # 'BestCandOnly' = only the best SR candidate in the event is saved (default)
                                                  # 'AllCands' = keep all SR candidates passing the full selection and analysis cuts
                                                  #   (including permutations of leptons).
                                                  # 'AllWithRelaxedMuId' = keep any SR candidate that can be made, even if leptons
                                                  #   don't pass ID cuts (useful for ID cut optimization studies).
                                                  # Note that this option does not affect the ZLLCand collection: for each
                                                  # CR that is activated, only the best candidate is stored.

# MELA Probabilities Dictionary:
melaSettings = getConf("probabilities", None)

# Process customizations - list of functions that operate on process
customizations = getConf("customizations", [])

# Input customizations - list of drop/keep actions
branchsel_in_ext = getConf("branchsel_in_ext", [])

# Outpuput customizations - list of drop/keep actions
branchsel_out_ext = getConf("branchsel_out_ext", [])


# Keep GenXS and GenBr for properly scaling samples with AC. 
genXS = getConf("GENXSEC", 1.)
genBR = getConf("GENBR", 1.)

from ZZAnalysis.NanoAnalysis.initializeMELA import * 
mela = initializeMELA(runMELA, LEPTON_SETUP)
                                                  
### Definition of analysis cuts
cuts = dict(
    ### lepton ID cuts
    muPt = 5.,
    elePt = 7.,
    #relIso = 0.35,
    relIso_ele = 1e9,
    relIso_mu = (1e9 if MUON_ID_BYMVA else 0.35),
    sip3d_ele = 4.,
    sip3d_mu = (8. if MUON_ID_BYMVA else 4.),
    dxy =  0.5,
    dz = 1.,
    fsr_dRET2 = 0.012,
    fsr_Iso = 1.8,
    muMva = -0.6,

    ## Relaxed ID without SIP (starting point for SIP-less CR)
    # Notes: Muon.nStations is numberOfMatchedStation, not numberOfMatches; also, muonBestTrackType!=2 is not available in nanoAODs
    muRelaxedIdNoSIP = (lambda l : (l.pt > cuts["muPt"]
                                    and abs(l.eta) < 2.4
                                    and abs(l.dxy) < cuts["dxy"]
                                    and abs(l.dz) < cuts["dz"]
                                    and (l.isGlobal or (l.isTracker and l.nStations>0)))),
    eleRelaxedIdNoSIP = (lambda l : (l.pt > cuts["elePt"]
                                     and abs(l.eta) < 2.5
                                     and abs(l.dxy) < cuts["dxy"]
                                     and abs(l.dz) < cuts["dz"])),

    passEleBDT = getEleBDTCut(LEPTON_SETUP, DATA_TAG, NANOVERSION, APPLYELECORR),

    passMuID = ((lambda l: ((l.isPFcand or (l.highPtId>0 and l.pt>200.))) and l.mvaLowPt > cuts["muMva"]) if MUON_ID_BYMVA else (lambda l: (l.isPFcand or (l.highPtId>0 and l.pt>200.)))),

    # Relaxed IDs used for CRs for fake rate method
    muRelaxedId  = (lambda l : cuts["muRelaxedIdNoSIP"](l) and abs(l.sip3d) < cuts["sip3d_mu"]),
    eleRelaxedId = (lambda l : cuts["eleRelaxedIdNoSIP"](l) and abs(l.sip3d) < cuts["sip3d_ele"]),

    # Full ID except for SIP (without isolation: FSR-corrected iso has to be applied on top, for muons)
    muFullIdNoSIP  = (lambda l, era : cuts["muRelaxedIdNoSIP"](l) and cuts["passMuID"](l)),
    eleFullIdNoSIP = (lambda l, era : cuts["eleRelaxedIdNoSIP"](l) and cuts["passEleBDT"](l)),

    # Full ID (without isolation: FSR-corrected iso has to be applied on top, for muons)
    muFullId  = (lambda l, era : cuts["muRelaxedId"](l) and cuts["passMuID"](l)),
    eleFullId = (lambda l, era : cuts["eleRelaxedId"](l) and cuts["passEleBDT"](l)),
    )

### Preselection to speed up processing.
if FILTER_EVENTS == 'NoFilter' :
    preselection = None
    postPresel =  lambda evt : (True)
else :
    if ADD_ALLEVENTS : # No preselection in the postprocessor; filter events in cloneBranches, which needs to see all events
        preselection = None
        if FILTER_EVENTS == 'Z' :
            postPresel = lambda evt : (evt.nMuon>=2 or evt.nElectron>=2)
        elif PROCESS_ZL or FILTER_EVENTS == '3L_20_10' :
            postPresel = lambda evt : (evt.nMuon+evt.nElectron>=3)
        else :
            postPresel = lambda evt : (evt.nMuon+evt.nElectron>=4)
    else : # Set a preselection for the postprocessor
        if FILTER_EVENTS == 'Z' :
            preselection = "(nMuon>=2 || nElectron>=2)"
        elif PROCESS_ZL or FILTER_EVENTS == '3L_20_10' :
            preselection = "nMuon+nElectron >= 3"
        else :
            preselection = "nMuon+nElectron >= 4"

### Input file specification
store = getConf("store","") # "/eos/cms/" for files available on eos; "root://cms-xrd-global.cern.ch/" for remote files
fileNames = getConf("fileNames", ["/store/mc/RunIIAutumn18NanoAODv7/GluGluHToZZTo4L_M125_13TeV_powheg2_JHUGenV7011_pythia8/NANOAODSIM/Nano02Apr2020_102X_upgrade2018_realistic_v21-v1/260000/BA6D7F40-ED5E-7D4E-AB14-CE8A9C5DE7EC.root",]) # to be set in calling .py
for i, file in enumerate(fileNames):
    fileNames[i] = store+file

localPath = os.environ['CMSSW_BASE']+"/src/ZZAnalysis/NanoAnalysis/"

### JSON
jsonFile = None
if not IsMC :
    if "UL" in DATA_TAG :
        if LEPTON_SETUP == 2016 :
            jsonFile = localPath+"test/prod/Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt"
        if LEPTON_SETUP == 2017 :
            jsonFile = localPath+"test/prod/Cert_294927-306462_13TeV_UL2017_Collisions17_GoldenJSON.txt"
        if LEPTON_SETUP == 2018 :
            jsonFile = localPath+"test/prod/Cert_314472-325175_13TeV_Legacy2018_Collisions18_JSON.txt"
#    elif LEPTON_SETUP == 2018 : #pre-UL, for comparisons with HIG-19-001; kept commented for future reference
#        jsonFile = localPath+"test/prod/Cert_314472-325175_13TeV_17SeptEarlyReReco2018ABC_PromptEraD_Collisions18_JSON.txt"
    elif LEPTON_SETUP == 2022 :
        jsonFile = localPath+"test/prod/Cert_Collisions2022_355100_362760_Golden.json"
    elif LEPTON_SETUP == 2023 :
        jsonFile = localPath+"test/prod/Cert_Collisions2023_366442_370790_Golden.json"
    elif LEPTON_SETUP == 2024 :
        jsonFile = localPath+"test/prod/Cert_Collisions2024_378981_386951_Golden.json"
    elif LEPTON_SETUP == 2025 :
        jsonFile = localPath+"test/prod/Cert_Collisions2025_391658_398903_Golden.json"
    else:        
        exit(1) #2016-17 pre-UL not supported

### Modules to be run

# Standard sequence used for both data and MC
reco_sequence = [lepFiller(cuts, LEPTON_SETUP, MUON_ID_BYMVA), # FSR and FSR-corrected iso; flags for passing IDs
                 ZZFiller(bestCandByMELA, mela,
                          isMC=IsMC,
                          year=LEPTON_SETUP,
                          data_tag=DATA_TAG,
                          processCR=PROCESS_CR,
                          addZL=PROCESS_ZL,
                          filter=FILTER_EVENTS,
                          candsToStore=CANDSTOSTORE,
                          debug=DEBUG), # Build ZZ candidates; choose best candidate; filter events with candidates
                 getJetIdProducer(LEPTON_SETUP, DATA_TAG, NANOVERSION),
                 jetFiller(year=LEPTON_SETUP), # Jets cleaning with leptons
                 ZZExtraFiller(IsMC, LEPTON_SETUP, DATA_TAG, PROCESS_CR, APPLYELECORR, APPLYMUCORR), # Additional variables to selected candidates
                 ]
recoProbFiller = None
if runMELA is not None:
    from ZZAnalysis.NanoAnalysis.RecoProbFiller import *
    recoProbFiller = RecoProbFiller(mela, NANOVERSION, melaSettings, processCR=PROCESS_CR)
    reco_sequence.append(recoProbFiller)  #Reco level angles and probabilities.

# Add muon scale corrections
if APPLYMUCORR :
    if LEPTON_SETUP < 2022 : # use Run2 Rochester corrections
        from ZZAnalysis.NanoAnalysis.modules.muonScaleResProducer_Rochester import muonScaleRes
        insertBefore(reco_sequence, 'lepFiller', muonScaleRes(LEPTON_SETUP, DATA_TAG, overwritePt=True, syncMode=SYNCMODE))
    else : # Run3 correction module
        from ZZAnalysis.NanoAnalysis.modules.muonScaleResProducer import getMuonScaleRes
        insertBefore(reco_sequence, 'lepFiller', getMuonScaleRes(LEPTON_SETUP, DATA_TAG, IsMC, overwritePt=True))
        
# Add ele scale corrections for Run 3 (already included Run2 v9 samples, but not in Run2 v15)
if APPLYELECORR and (LEPTON_SETUP >=2022 or NANOVERSION>=15):
    from ZZAnalysis.NanoAnalysis.modules.eleScaleResProducer import getEleScaleRes
    insertBefore(reco_sequence, 'lepFiller', getEleScaleRes(LEPTON_SETUP, DATA_TAG, IsMC, overwritePt=True))

# Add jet corrections and veto maps
if APPLYJETCORR:
    if LEPTON_SETUP >= 2022:  # FIXME: To be set up for Run2
        from ZZAnalysis.NanoAnalysis.modules.jetJERC import getJetCorrected
        jetCorrector = getJetCorrected(LEPTON_SETUP, DATA_TAG, IsMC, JES_SPLITTING, overwritePt=True)
        insertBefore(reco_sequence, 'jetFiller', jetCorrector)
        if recoProbFiller is not None and COMPUTE_JET_VARIATIONS_MELA:
            recoProbFiller.setJetVariations(jetCorrector)

    from ZZAnalysis.NanoAnalysis.modules.jetVMAP import getJetVetoMap
    insertBefore(reco_sequence, 'jetFiller', getJetVetoMap(LEPTON_SETUP, DATA_TAG))

if LEPTON_SETUP >=2022 :
    from ZZAnalysis.NanoAnalysis.modules.jetBtagProducer import getJetBtagProducer
    insertBefore(reco_sequence, 'jetFiller', getJetBtagProducer(LEPTON_SETUP, DATA_TAG, IsMC, IsSIGNAL))

# Special modules to be applied before the reco_sequence, that may filter events
pre_sequence = [triggerAndSkim(isMC=IsMC, PD=PD, era=LEPTON_SETUP, passThru=TRIGPASSTHROUGH),  # Filter for good PV and trigger requirements; apply PD precedence rules for data
                ]
# Special modules to be applied after the reco_sequence (ie only for selected events)
post_sequence = []

if IsMC:
    from ZZAnalysis.NanoAnalysis.modules.puWeightProducer import *
    from ZZAnalysis.NanoAnalysis.lepDataMCWeight import *
    insertBefore(reco_sequence, 'ZZExtraFiller', lepDataMCWeight(LEPTON_SETUP, DATA_TAG, muonIdByMVA = MUON_ID_BYMVA))

    # Weights computation, to be placed in pre or post sequences based on the configuration
    from ZZAnalysis.NanoAnalysis.weightFiller import weightFiller
    weights = weightFiller(XSEC, APPLY_K_NNLOQCD_ZZGG, APPLY_K_NNLOQCD_NLOEW_ZZQQB, APPLY_QCD_GGF_UNCERT, LEPTON_SETUP)
    
    #Protect against writing a bunch of 1's. 
    if (genXS != 1) and (genBR != 1): 
        from ZZAnalysis.NanoAnalysis.genXSFiller import * 
        post_sequence.append(genXSFiller(genXS,genBR))
    

    from ZZAnalysis.NanoAnalysis.mcTruthAnalyzer import *
    mcTruth = mcTruthAnalyzer() # Gen final state etc.

    # from ZZAnalysis.NanoAnalysis.genExtraFiller import *
    # post_sequence.append(genExtraFiller(mela)) Gen-level angles (not to be confused with LHE-level angles, filled by LHEAngProbFiller
    
    if ADD_LHE_PROB:
        if runMELA == False:
            print("ADD_LHE_PROB requires runMELA=True")
            exit(1)
        from ZZAnalysis.NanoAnalysis.LHEAngProbFiller import * 
        if NANOVERSION >= 15:
            from ZZAnalysis.NanoAnalysis.LHEFiller import * 
            post_sequence.append(LHEFiller())
        post_sequence.append(LHEAngProbFiller(mela, NANOVERSION, melaSettings))
    
    if ADD_ALLEVENTS: # Add modules that produce the variables to be stored for all events at the beginning
        from ZZAnalysis.NanoAnalysis.genFiller import *
        from ZZAnalysis.NanoAnalysis.cloneBranches import *
        pre_sequence = [puWeight(LEPTON_SETUP, DATA_TAG),
                        mcTruth, # for GenZZ_FinalState
                        weights, 
                        genFiller(mela, dump=False),
                        cloneBranches(treeName='AllEvents',
                                      varlist=['run', 'luminosityBlock', 'event',
                                               'GenDressedLepton_*',
                                               'FidDressedLeps_*',
                                               'FidZ*',
                                               'LHE*Weight',
                                               'passedFiducial',
                                               'Generator_weight',
                                               'puWeight*',
                                               'overallEventWeight',
                                               'Pileup_nTrueInt',
                                               'HTXS_*',
                                               'GenJet*',
                                               *(['ggH_NNLOPS_Weight'] if APPLY_QCD_GGF_UNCERT else []),
                                               'GenZZ_FinalState',
                                               ],
                                      #Stop further processing for events that don't have 4 reco leps
                                      continueFor = postPresel
                                      ),
                        ] + pre_sequence

    else : # Add them at the end, so that they are run only for selected events
        post_sequence.extend([puWeight(LEPTON_SETUP,DATA_TAG),
                              mcTruth,
                              weights,
                              #genFiller(mela, dump=False), # Not required when ADD_ALLEVENTS = False?
                              ])
else : # Data
    post_sequence = []


ZZSequence = pre_sequence + reco_sequence + post_sequence

if CANDSTOSTORE == 'AllWithRelaxedMuId' : # Add extra variables for ID studies
    from ZZAnalysis.NanoAnalysis.ZZIDStudies import *
    insertAfter(ZZSequence, 'ZZFiller', ZZIDStudies(doMuons=False, doElectrons=True))

### Filters for branches that 
branchsel_Electron = ['drop Electron_cut*', 'drop Electron_dr*', 'drop Electron_isPFcand', 'drop Electron_jet*', 'drop Electron_mini*', 'drop Electron_mva*', 'keep Electron_mvaHZZIso', 'drop Electron_photonIdx', 'drop Electron_seedi*', 'drop Electron_vid*',
                       *(['drop Electron_PreshowerEnergy', 'drop Electron_gsf*','keep Electron_mvaIso_WPHZZ', 'drop Electron_pfRelIso04_all', 'drop Electron_promptMVA'] if NANOVERSION>12 else [])]

branchsel_Muon = ['drop Muon_jet*', 'drop Muon_medium*', 'drop Muon_mini*', 'drop Muon_multi*', 'drop Muon_mva*', 'keep Muon_mvaLowPt', 'drop Muon_pfIsoId', 'drop Muon_pfRelIso04_all', 'drop Muon_puppiIsoId', 'drop Muon_soft*', 'drop Muon_tight*', 'drop Muon_tk*', 'drop Muon_triggerIdLoose', 'drop Muon_tune*',
                *(['drop Muon_promptMVA'] if NANOVERSION>12 else [])]
branchsel_Jet = ['drop Jet_PNet*', 'drop Jet_btag*', 'keep Jet_btagDeepFlavB', 'keep Jet_btagPNetB', 'keep Jet_btag*ParTAK4B', 'drop Jet_hf*', 'keep Jet_*EF', 'drop Jet_muonSubtr*',
                *(['drop Jet_UParT*', 'drop Jet_puIdDisc'] if NANOVERSION>12 else [])]

### Branches to be read and written to output
branchsel_in = ['drop FatJet_*',
                'drop IsoTrack*',
                'drop L1_*',
                'drop Photon*',
                'drop SV_*',
                'drop SoftActivityJet_*',
                'drop SubJet*',
                'drop Tau*',
                *(branchsel_Electron),
                *(branchsel_Muon),
                *(branchsel_Jet),                
                ]

branchsel_out = ['drop *',
                 'keep run',
                 'keep event',
                 'keep luminosityBlock',
                 'keep Flag*',
                 'keep Electron*',
                 'keep Muon*',
                 'keep Lepton*',
                 'keep Jet*',
                 'keep nCleanedJet*',
                 'keep FsrPhoton*',
                 # individual HLT bits are different in different data periods/eras and this causes some problems with merging data files
                 # 'keep HLT_Ele*',
                 # 'keep HLT_DoubleEle*',
                 # 'keep HLT_Mu*',
                 # 'keep HLT_DiMu*',
                 # 'keep HLT_TripleMu*',
                 # 'keep HLT_IsoMu*',
                 'keep HLT_passZZ*',
                 'keep best*', # best candidate indices
                 'keep Z*', # Z, ZZ, ZLL candidates
                 #'keep PV*',
                 #'keep Flag*',
                 *(['keep MET_pt'] if NANOVERSION <=12 else ['keep PFMET_pt']),
                 *(['keep LHEMela*'] if ADD_LHE_PROB else []),
                 *(branchsel_Electron),
                 *(branchsel_Muon),
                 *(branchsel_Jet),                
                 ]

if IsMC:
    branchsel_in.extend(['drop GenIsolatedPhoton_*',
                         ])
    branchsel_out.extend(['keep GenPart*',
                          'keep GenZZ*',
                          'keep *eight', # Generator_weight + custom weights
                          *(['keep KFactor*'] if (APPLY_K_NNLOQCD_ZZGG>0 or APPLY_K_NNLOQCD_NLOEW_ZZQQB) else []),
                          'keep puWeight*',
                          'keep HTXS_*',
                          'keep Pileup*',
                          'keep GenJet_*',
                          #'keep Generator*',
                          #'keep PV*',
                          *(['keep genxsec','keep genbr'] if (genXS != 1) and (genBR != 1) else [])
                        ])

    if ADD_ALLEVENTS : # Gen-level variables that are relevant only for signals
        branchsel_out.extend(['keep GenDressedLepton_*',
                              'keep FidDressedLeps_*',
                              'keep FidZ*',
                              'keep passedFiducial',
                              'keep LHEPart*',
                              'keep HTXS_*',
                              'keep LHEMela*'
                              ])

branchsel_in.extend(branchsel_in_ext)
branchsel_out.extend(branchsel_out_ext)

from PhysicsTools.NanoAODTools.postprocessing.framework.postprocessor import PostProcessor
p = PostProcessor(".", fileNames,
                  prefetch=True, longTermCache=False,
                  cut=preselection, # pre-selection cuts (to speed up processing)
                  branchsel=branchsel_in, # select branches to be read
                  outputbranchsel=branchsel_out, # select branches to be written out
                  jsonInput=jsonFile, # path of json file for data
                  modules=ZZSequence,
                  noOut=False, # True = do not write out skimmed nanoAOD file
                  haddFileName="ZZ4lAnalysis.root", # name of output nanoAOD file
#                  histFileName="histos.root", histDirName="plots", # file containing histograms
                  maxEntries=0, # Number of events to be read
                  firstEntry=0, # First event to be read
                  provenance = False
                  )

for cf in customizations :
    print(f"Applying process customization: {cf.__name__}")
    cf(p)

# Print sequence to be run:
print("Sequence to be run:")
for mod in p.modules:
    print(" ", mod.__class__.__name__)
print ("", flush=True)

### Run command should be issued by the calling scripy
# p.run()
