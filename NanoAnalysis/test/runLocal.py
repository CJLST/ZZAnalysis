#!/usr/bin/env python3
###
# Example for running the analysis locally, after customizing variables.
# Run with: 
# python runLocal.py
###
from __future__ import print_function
from ZZAnalysis.NanoAnalysis.tools import setConf, getConf, insertAfter

# Check that the checkout recipe has been properly updated 
from ZZAnalysis.AnalysisStep.validateCheckout import validateCheckout 
if not validateCheckout() :
    exit(1)

#SampleToRun = "MCsync_2018ULv15" # v15 2018UL nano
#SampleToRun = "Data2022"
SampleToRun = "MC2022EE"
#SampleToRun = "MC2023postBPix"
#SampleToRun = "Data2024"
#SampleToRun = "MC2024"
#SampleToRun = "MELA_Test"
#SampleToRun = "MELA_VBS_ZZjj-EWK"
#SampleToRun = "forNanoDoc" # To prepare variable lists with inspectNanoFile.py

### Obsolete Run2 samples
#SampleToRun = "ggh125_2018UL_v2"
#SampleToRun = "MCsync_2018Rereco_v7" # for mini vs nano sync
#SampleToRun = "MCsync_2017UL_v9" # for mini vs nano sync

### Customize processing variables.
#setConf("runMELA", False)
#setConf("bestCandByMELA", False)
#setConf("APPLYMUCORR", False)
#setConf("APPLYELECORR", False)

## Force filling K factors and weights (default: all off)
#setConf("APPLY_K_NNLOQCD_ZZGG", 1) # 0:None; 1: NNLO/LO; 2: NNLO/NLO; 3: NLO/LO
#setConf("APPLY_K_NNLOQCD_NLOEW_ZZQQB", True) # K-factor for qqZZ
#setConf("APPLY_QCD_GGF_UNCERT", True) # K-factor for ggZZ

setConf("PROCESS_CR", True)
setConf("PROCESS_ZL", True)
setConf("DEBUG", False)
#setConf("IsSIGNAL", True) # required for btagging corrections for signals; also adds AllEvents tree (extra tree of gen info for all events)
#setConf("ADD_ALLEVENTS", True) # Add extra tree of gen info for all events
#setConf("FILTER_EVENTS", 'Z') # Store all events which contain a good Z candidate
#setConf("FILTER_EVENTS", '3L_20_10') # for trigger studies
#setConf("FILTER_EVENTS", 'NoFilter') # don't skip events with no candidates
#setConf("TRIGPASSTHROUGH", True) #don't skip events failing triggers
#setConf("APPLYJETCORR", False)
setConf("COMPUTE_JET_VARIATIONS_MELA", False)
#setConf("CANDSTOSTORE",'AllWithRelaxedMuId')

json = None #replace this if needed

################################################################################
if SampleToRun == "Data2022" :
    # 2022 data sample from /MuonEG/Run2022D-PromptNanoAODv10_v1-v1/NANOAOD
    setConf("IsMC", False)
    setConf("LEPTON_SETUP", 2022)
    setConf("PD", "any")
    setConf("SAMPLENAME", "test")
    setConf("TRIGPASSTHROUGH", True)
    setConf("store","root://cms-xrd-global.cern.ch/")
    setConf("fileNames",[
        "/store/data/Run2022D/MuonEG/NANOAOD/PromptNanoAODv10_v2-v1/50000/68f42f42-3274-46ec-b23d-bfadc13012c2.root",
        ])

################################################################################
elif SampleToRun == "Data2024" :
    setConf("DATA_TAG","")
    setConf("PD","any")
    setConf("PROCESS_CR",True)
    setConf("PROCESS_ZL",True)
#    setConf("FILTER_EVENTS","Z")
    setConf("NANOVERSION",15)
    setConf("LEPTON_SETUP",2024)
    setConf("IsMC",False)
    setConf("SAMPLENAME","MuonEG2024Cv1")
    setConf("XSEC",-1.0)
    setConf("fileNames",['root://cms-xrd-global.cern.ch//store/data/Run2024C/MuonEG/NANOAOD/MINIv6NANOv15-v1/2530000/694ee48f-c22e-4ae3-83f8-19f98edb481b.root',
                         #'root://cms-xrd-global.cern.ch//store/data/Run2024C/MuonEG/NANOAOD/MINIv6NANOv15-v1/2530000/d5d27820-494a-4dba-aadb-d1d210a90a33.root'
                         ])

################################################################################
elif SampleToRun == "ggh125_2018UL_v2" : ### 2018 UL test sample
    setConf("SAMPLENAME", "ggH125")
    setConf("XSEC", 48.58*0.0002745)
    setConf("LEPTON_SETUP", 2018)
    setConf("NANOVERSION", 9)    
    setConf("DATA_TAG", "UL")
    setConf("IsSIGNAL", True)
    setConf("store","root://cms-xrd-global.cern.ch/")
    setConf("fileNames",[
        "/store/mc/RunIISummer20UL18NanoAODv2/WplusH_HToZZTo4L_M125_TuneCP5_13TeV_powheg2-minlo-HWJ_JHUGenV7011_pythia8/NANOAODSIM/106X_upgrade2018_realistic_v15_L1v1-v1/270000/3B6A5CB5-2B7C-924D-85B4-FC3B0C1F4909.root",
        ])

################################################################################
elif SampleToRun == "MCsync_2017UL_v9" :
    # Custom-reprocessed Rereco nanoAOD file with updated FSR and electron MVA,
    # no packing for genparticle p3; 26000 events
    # corresponding to:/store/mc/RunIISummer20UL17MiniAODv2/GluGluHToZZTo4L_M125_TuneCP5_13TeV_powheg2_JHUGenV7011_pythia8/MINIAODSIM/106X_mc2017_realistic_v9-v2/130000/3E4E8D55-3993-2B43-AF3B-7AB45BBE0BDA.root
    setConf("SAMPLENAME", "ggH125")
    setConf("XSEC", 48.58*0.0002745)
    setConf("LEPTON_SETUP", 2017)
    setConf("NANOVERSION", 10) # variable defined as per nanoAOD v10 (notably electron_mvaHZZIso)
    setConf("DATA_TAG", "UL")
    setConf("IsSIGNAL", True)
    setConf("store","")
    setConf("fileNames",["/eos/user/n/namapane/H4lnano/ggH125_2017UL_fixedFSR.root"])
#    setConf("fileNames",["/eos/user/n/namapane/H4lnano/ggH125_2017UL_fixedFSR_nopacking.root"]) # with no packing of muon eta, phi, mass


################################################################################
elif SampleToRun == "MCsync_2018Rereco_v7" :
     # Custom-reprocessed Rereco nanoAOD file with updated FSR,
     # corresponding to:/store/mc/RunIIAutumn18NanoAODv7/GluGluHToZZTo4L_M125_13TeV_powheg2_JHUGenV7011_pythia8/NANOAODSIM/Nano02Apr2020_102X_upgrade2018_realistic_v21-v1/260000/BA6D7F40-ED5E-7D4E-AB14-CE8A9C5DE7EC.root
    setConf("APPLYMUCORR", True)
    setConf("SAMPLENAME", "ggH125")
    setConf("XSEC", 48.58*0.0002745)
    setConf("NANOVERSION", 9)
    setConf("IsSIGNAL", True)
    setConf("store","")
    setConf("fileNames",["/eos/user/n/namapane/H4lnano/ggH125_fixedFSR.root"])

################################################################################
elif SampleToRun == "MCsync_2018ULv15" :
    # 2018 UL, v15; LSs in json are included in parent /store/mc/RunIISummer20UL18MiniAODv2/GluGluHToZZTo4L_M125_TuneCP5_13TeV_powheg2_JHUGenV7011_pythia8/MINIAODSIM/106X_upgrade2018_realistic_v16_L1v1-v1/240000/E6F5DEE7-DAC9-E14E-8362-8A0EFF7B38CD.root
    setConf("SAMPLENAME", "ggH125")
    setConf("XSEC", 48.58*0.0002745)
    setConf("NANOVERSION", 15)
    setConf("DATA_TAG", "UL") 
    setConf("LEPTON_SETUP", 2018)
    setConf("IsSIGNAL", True)
    setConf("SYNCMODE", True) # Force muon resolution correction with fixed +1 sigma smearing (only for Run2 muon "Rochester" corrections)
    setConf("APPLY_QCD_GGF_UNCERT", True) # for ggH
    setConf("APPLYELECORR", False) # Turned on for sync since smearings are different than in mini (and corrections are now Et-dependent)
#    setConf("APPLYJETCORR", False)
    setConf("store","root://cms-xrd-global.cern.ch/")
    setConf("fileNames",["/store/mc/RunIISummer20UL18NanoAODv15/GluGluHToZZTo4L_M125_TuneCP5_13TeV_powheg2_JHUGenV7011_pythia8/NANOAODSIM/150X_mc2018_realistic_v1-v1/130000/501e594d-38c4-4ab1-8a86-ec8b2663173c.root"])
    json = {"1": [[847,848],[871,873],[874,875],[901,902]]}

################################################################################
elif SampleToRun == "MC2022EE" :
    # 2022 MC sample
    setConf("SAMPLENAME", "ggH125")
    setConf("DATA_TAG", "")
    setConf("XSEC", 52.23*0.0002745)
    setConf("LEPTON_SETUP", 2022)
    setConf("IsMC", True)
    setConf("store","root://cms-xrd-global.cern.ch/")
    setConf("APPLY_QCD_GGF_UNCERT", True) # for ggH
    setConf("IsSIGNAL", True)
#   setConf("MUON_ID_BYMVA", True)
    setConf("fileNames",[
        "/store/mc/Run3Summer22EENanoAODv12/GluGluHtoZZto4L_M-125_TuneCP5_13p6TeV_powheg2-JHUGenV752-pythia8/NANOAODSIM/130X_mcRun3_2022_realistic_postEE_v6-v2/2540000/25c8f5ff-9de0-4a0c-9e2f-757332ad392f.root", # 13158 events
#        "/store/mc/Run3Summer22EENanoAODv12/GluGluHtoZZto4L_M-125_TuneCP5_13p6TeV_powheg2-JHUGenV752-pythia8/NANOAODSIM/130X_mcRun3_2022_realistic_postEE_v6-v2/2530000/8f306f2b-1284-41b8-a98f-744267f64b9c.root",
        ])
#    json = {"1": [[1245, 1245],[1306, 1306],[1410, 1410],[1692, 1692],[1903, 1903],[1910, 1910],[1915, 1915],[1927, 1927],[1939, 1939],[1940, 1940],[1944, 1944],[1945, 1945],[1956, 1956],[1960, 1960],[1965, 1965],[1967, 1967],[1968, 1968],[1969, 1969],[2104, 2104]]}

################################################################################
elif SampleToRun == "MC2023postBPix" :
    # 2023 MC sample
    setConf("SAMPLENAME", "ggH125")
    setConf("DATA_TAG", "post_BPix")
    setConf("XSEC", 52.23*0.0002745)
    setConf("LEPTON_SETUP", 2023)
    setConf("IsMC", True)
    setConf("IsSIGNAL", True)
    setConf("store","root://cms-xrd-global.cern.ch/")
    setConf("APPLY_QCD_GGF_UNCERT", True) # for ggH
    setConf("fileNames",[
        "/store/mc/Run3Summer23BPixNanoAODv12/GluGluHtoZZto4L_M-125_TuneCP5_13p6TeV_powheg-jhugen-pythia8/NANOAODSIM/130X_mcRun3_2023_realistic_postBPix_v6-v2/50000/4daf03b4-93c9-4d35-bf53-738bb6cba90e.root", # 12 kevts
        ])

################################################################################
elif SampleToRun == "MC2024" :
    setConf("NANOVERSION", 15)
    setConf("DATA_TAG", "")
    setConf("XSEC", 0.5677*0.0002745)
    setConf("LEPTON_SETUP", 2024)
    setConf("IsMC", True)
    setConf("IsSIGNAL", True)
    setConf("store","root://cms-xrd-global.cern.ch/")
    setConf("APPLY_QCD_GGF_UNCERT", True) # for ggH
    setConf("fileNames",[
        "/store/mc/RunIII2024Summer24NanoAODv15/GluGluH-Hto2Zto4L_Par-M-125_TuneCP5_13p6TeV_powheg-jhugen-pythia8/NANOAODSIM/150X_mcRun3_2024_realistic_v2-v2/110000/fcc025d8-d80b-4d98-a1b7-d0ea0a6df703.root" # 10000 evts
        #"/store/mc/RunIII2024Summer24NanoAODv15/WminusH-Hto2Zto4L_Par-M-125_TuneCP5_13p6TeV_powhegMINLO-jhugen-pythia8/NANOAODSIM/150X_mcRun3_2024_realistic_v2-v2/120000/cbb0799a-f7e4-49cb-b5ba-71693538169b.root", # 11520 events
        #"/store/mc/RunIII2024Summer24NanoAODv15/TTH-Hto2Zto4L_Par-M-124p5_TuneCP5_13p6TeV_powheg-jhugen-pythia8/NANOAODSIM/150X_mcRun3_2024_realistic_v2-v2/2560000/710f4c8a-1f0f-42aa-845c-b0f227f3ffdc.root" # ttH
        # "/store/mc/RunIII2024Summer24NanoAODv15/DYto2E-4Jets_Bin-MLL-50_TuneCP5_13p6TeV_madgraphMLM-pythia8/NANOAODSIM/150X_mcRun3_2024_realistic_v2-v3/2530000/3586853d-64ed-4ad6-b8c6-3f3688d10398.root" # DY file with large event numbers, for debugging
        ])


################################################################################
elif SampleToRun == "forNanoDoc" :
    # Create a file with a complete set of variables to feed to inspectNanoFile to generate variable documentation
    setConf("SAMPLENAME", "ggH125")
    setConf("DATA_TAG", "post_EE")
    setConf("XSEC", 52.23*0.0002745)
    setConf("LEPTON_SETUP", 2022)
    setConf("IsMC", True)
    setConf("store","root://cms-xrd-global.cern.ch/")
    setConf("runMELA", True)
    setConf("APPLYMUCORR", True)
    setConf("APPLYELECORR", True)
    setConf("APPLYJETCORR", True)
    setConf("IsSIGNAL", True)
    # bkg K-factors require LHEAngProbFiller to be run before weightFiller,
    # which is incompatible with IsSIGNAL which imples ADD_ALLEVENTS
    # setConf("APPLY_K_NNLOQCD_ZZGG", 1)
    # setConf("APPLY_K_NNLOQCD_NLOEW_ZZQQB", True)
    setConf("APPLY_QCD_GGF_UNCERT", True)
    setConf("PROCESS_CR", True)
    setConf("PROCESS_ZL", True)
    setConf("IsSIGNAL", True) 
    import prod.pyFragments.DefaultProbs
    setConf("fileNames",["/store/mc/Run3Summer22EENanoAODv12/GluGluHtoZZto4L_M-125_TuneCP5_13p6TeV_powheg2-JHUGenV752-pythia8/NANOAODSIM/130X_mcRun3_2022_realistic_postEE_v6-v2/2540000/25c8f5ff-9de0-4a0c-9e2f-757332ad392f.root"])
    # Generate doc with: 
    # ./inspectNanoFile.py 25c8f5ff-9de0-4a0c-9e2f-757332ad392f_Skim.root --docmd ZZ4lNanoDoc.md

################################################################################
elif SampleToRun == "MELA_Test" : 
    setConf("SAMPLENAME", "ggH125")
    setConf("LEPTON_SETUP", 2022)  
    setConf("XSEC", 290.58626*0.0002745)
    setConf("GENXSEC", 580.006)
    setConf("GENBR", 0.0002745)
    setConf("IsMC", True)
    setConf("IsSIGNAL", True)
    setConf("APPLY_QCD_GGF_UNCERT", True) # for ggH
    setConf("NANOVERSION", 15)
    setConf("store","root://cms-xrd-global.cern.ch/")
    # Add probabilities 
    import prod.pyFragments.EFT_RecoProbs
    # import prod.pyFragments.contextTest
    import prod.pyFragments.DefaultProbs
    import prod.pyFragments.LHE_Probs_ggH0PM_M125
    setConf("fileNames", [
        "/store/mc/RunIII2024Summer24NanoAODv15/GluGluH-Hto2Zto4L_Par-M-125_TuneCP5_13p6TeV_powheg-jhugen-pythia8/NANOAODSIM/150X_mcRun3_2024_realistic_v2-v2/110000/a9e03ff9-2146-4aff-bd26-69abcb98359f.root" # 10000 evts
    ])
    

elif SampleToRun.startswith("MELA_VBS"):
    setConf("LEPTON_SETUP", 2024)
    setConf("IsMC", True)
    setConf("NANOVERSION", 15)
    setConf("store", "root://cms-xrd-global.cern.ch/")

    setConf("probabilities", [])
    import prod.pyFragments.VBS_probs

    if(SampleToRun == "MELA_VBS_ZZjj-EWK"):
        setConf("SAMPLENAME", "ZZjj-EWK")
        setConf("fileNames", [
            "/store/mc/RunIII2024Summer24NanoAODv15/ZZJJto4L-EWK_TuneCP5_13p6TeV_madgraph-pythia8/NANOAODSIM/150X_mcRun3_2024_realistic_v2-v2/110000/3ef8745a-d896-4db5-98cc-a6992fd2636d.root"
        ])
    elif(SampleToRun == "MELA_VBS_ZZjj-QCD"):
        setConf("SAMPLENAME", "ZZjj-QCD")
        setConf("fileNames", [
            "/store/mc/RunIII2024Summer24NanoAODv15/ZZJJto4L-QCD_TuneCP5_13p6TeV_madgraph-pythia8/NANOAODSIM/150X_mcRun3_2024_realistic_v2-v2/120000/a92b9c18-7301-41a9-b932-00fae13831de.root"
        ])
    else:
        raise ValueError("unknown sample %s" %(sample))


################################################################################
### Tweak postprocessor parameters as necessary

def customizeProcessForLocal(p) :
    p.prefetch=True # Prefetch remote files
    p.longTermCache=True # keep prefetched files (useful for rerunning tests several times)
    if len(p.inputFiles) == 1 :
        p.haddFileName = None # Skip final hadd

    p.json = json # replace JSON
        
    ### Run only on the first N events in the file
    #p.maxEntries = 10000

    ### Select specific events to debug
    #p.cut = "run==316239  && luminosityBlock==226 && event==284613817"

    ### Print out detailed candidate information for debug purposes
    #from ZZAnalysis.NanoAnalysis.dumpEvents import dumpEvents
    #p.cut = None # Remove preselction
    #insertAfter(p.modules,"lepFiller",dumpEvents(level=-1,nanoVersion=getConf("NANOVERSION", 15)))

    ### Dump MC and LHE history for selected events
    #from ZZAnalysis.NanoAnalysis.mcHistoryDump import mcHistoryDump
    #p.modules.append(mcHistoryDump( printGen=True, printLHE=True))

    ### Read all branches
    #p.branchsel=None 
    #p.outputbranchsel=None #Output all branches

    
setConf("customizations", customizeProcessForLocal, append=True) 


#####################################################################
### This import should be done AFTER all configuration (setConf calls)
from ZZAnalysis.NanoAnalysis.nanoZZ4lAnalysis import *
######################################################################

### Run the postprocessor
p.run()
