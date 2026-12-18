# H4l nanoAOD file format documentation
This document is generated automatically with:  
`./inspectNanoFile.py ZZ4lAnalysis.root --docmd ZZ4lNanoDoc.md`

Jump to:

* [Events tree](#events-tree-content)
* [AllEvents tree](#allevents-tree-content)
* [Runs tree](#runs-tree-content)
* [LuminosityBlocks tree](#luminosityblocks-tree-content)
## Events tree content

| Collection | Description |
| - | - |
| [**Electron**](#electron) | slimmedElectrons after basic selection (pt > 5 ) |
| [**FidDressedLeps**](#fiddressedleps) | gen dressed leps for fiducial analysis |
| [**FidZ**](#fidz) | Zs made of FidDressedLeps |
| [**FidZ1**](#fidz1) | FidZ1_mass/F |
| [**FidZ2**](#fidz2) | FidZ2_mass/F |
| [**FidZZ**](#fidzz) | Index of 1st Z1 daughter in FidDressedLeps collection |
| [**Flag**](#flag) | Trigger/flag bit (process: PAT) |
| [**FsrPhoton**](#fsrphoton) | Final state radiation photons emitted by muons or electrons |
| [**GenDressedLepton**](#gendressedlepton) | Dressed leptons from Rivet-based ParticleLevelProducer |
| [**GenJet**](#genjet) | slimmedGenJets, i.e. ak4 Jets made with visible genparticles |
| [**GenPart**](#genpart) | interesting gen particles  |
| [**GenZZ**](#genzz) | product of pdgId of the four gen leptons from ZZ decay |
| [**Generator**](#generator) | MC generator weight |
| [**HLT**](#hlt) | pass ZZ Ele triggers |
| [**HTXS**](#htxs) | number of jets with pt>25 GeV as identified in HTXS |
| [**Jet**](#jet) | slimmedJetsPuppi, i.e. ak4 PFJets Puppi with JECs applied, after basic selection (pt > 15) |
| [**JetLeadingIdx**](#jetleadingidx) | index of leading jet after cleaning |
| [**JetSubleadingIdx**](#jetsubleadingidx) | index of subleading jet after cleaning |
| [**LHEMela**](#lhemela) | In the Higgs" rest frame, theta_1 is the angle between the momentum of Z1 and the momentum of one of its decay products. |
| [**LHEPart**](#lhepart) | PDG ID of LHE particles |
| [**LHEPdfWeight**](#lhepdfweight) | LHE pdf variation weights (w_var / w_nominal) for LHA IDs 325300 - 325402 |
| [**LHEReweightingWeight**](#lhereweightingweight) |  |
| [**LHEScaleWeight**](#lhescaleweight) | LHE scale variation weights (w_var / w_nominal); [0] is renscfact=0.5d0 facscfact=0.5d0 ; [1] is renscfact=0.5d0 facscfact=1d0 ; [2] is renscfact=0.5d0 facscfact=2d0 ; [3] is renscfact=1d0 facscfact=0.5d0 ; [4] is renscfact=1d0 facscfact=1d0 ; [5] is renscfact=1d0 facscfact=2d0 ; [6] is renscfact=2d0 facscfact=0.5d0 ; [7] is renscfact=2d0 facscfact=1d0 ; [8] is renscfact=2d0 facscfact=2d0  |
| [**Lepton**](#lepton) | Merged Electron + Muon collection |
| [**MET**](#met) | pt |
| [**Muon**](#muon) | slimmedMuons after basic selection (pt > 15 \|\| (pt > 3 && (passed("CutBasedIdLoose") \|\| passed("SoftCutBasedId") \|\| passed("SoftMvaId") \|\| passed("CutBasedIdGlobalHighPt") \|\| passed("CutBasedIdTrkHighPt")))) |
| [**PSWeight**](#psweight) | PS weights (w_var / w_nominal);   [0] is ISR=2 FSR=1; [1] is ISR=1 FSR=2[2] is ISR=0.5 FSR=1; [3] is ISR=1 FSR=0.5; |
| [**Pileup**](#pileup) | the number of pileup interactions that have been added to the event in the current bunch crossing |
| [**ZCand**](#zcand) | Z candidates passing the full H4l selection |
| [**ZLCand**](#zlcand) | Index of extra lep for the ZL CR |
| [**ZLLCand**](#zllcand) | Z+LL control region candidates |
| [**ZLLbest2P2FIdx**](#zllbest2p2fidx) | best candidate for the 2P2F CR |
| [**ZLLbest3P1FIdx**](#zllbest3p1fidx) | best candidate for the 3P1F CR |
| [**ZLLbestSSIdx**](#zllbestssidx) | best candidate for the SS CR |
| [**ZZCand**](#zzcand) | ZZ candidates passing the full H4l selection |
| [**bestCandIdx**](#bestcandidx) | Index of seleced ZZCand candidate in the event |
| [**bestZ**](#bestz) | data/MC efficiency correction weight for best Z in the event |
| [**bestZIdx**](#bestzidx) | Best Z in the event (mass closest to mZ) |
| [**event**](#event) | event/l |
| [**genWeight**](#genweight) | generator weight |
| [**ggH**](#ggh) | Reweighting for ggH as a function of njets and pT |
| [**luminosityBlock**](#luminosityblock) | luminosityBlock/i |
| [**nCleanedJetsPt30**](#ncleanedjetspt30) | number of cleaned jets above 30 GeV |
| [**nCleanedJetsPt30BTagged**](#ncleanedjetspt30btagged) | number of cleaned jets above 30 GeV passing the b-tagging requirement |
| [**overallEventWeight**](#overalleventweight) | Event weight: Generator_weight*XS*puWeight*(relevant k-factors where applicable). Must be normalized by sum of genEventSumw in the Runs tree |
| [**passedFiducial**](#passedfiducial) | event passes fiducial selection at gen level |
| [**puWeight**](#puweight) | puWeight/F |
| [**puWeightDn**](#puweightdn) | puWeightDn/F |
| [**puWeightUp**](#puweightup) | puWeightUp/F |
| [**run**](#run) | run/i |

## Events tree detail

### <a id='electron'></a>Electron [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **Electron_ZZFullId** | Bool_t| pass H4l full ID selection |
| **Electron_ZZFullSel** | Bool_t| pass H4l full SR selection (for electrons,=FullID) |
| **Electron_ZZFullSelNoSIP** | Bool_t| pass H4l full ID without SIP (base for CR SIP  method) |
| **Electron_ZZRelaxedId** | Bool_t| pass H4l relaxed ID including SIP (base for SS and OS CRs) |
| **Electron_ZZRelaxedIdNoSIP** | Bool_t| pass H4l relaxed ID without SIP (widest subset of cuts commont to all CRs) |
| **Electron_charge** | Int_t| electric charge |
| **Electron_convVeto** | Bool_t| pass conversion veto |
| **Electron_dataMC** | Float_t| data/MC correction |
| **Electron_dataMCUnc** | Float_t| data/MC correction relative uncertainty |
| **Electron_deltaEtaSC** | Float_t| delta eta (SC,ele) with sign |
| **Electron_dxy** | Float_t| dxy (with sign) wrt first PV, in cm |
| **Electron_dxyErr** | Float_t| dxy uncertainty, in cm |
| **Electron_dz** | Float_t| dz (with sign) wrt first PV, in cm |
| **Electron_dzErr** | Float_t| dz uncertainty, in cm |
| **Electron_eInvMinusPInv** | Float_t| 1/E_SC - 1/p_trk |
| **Electron_energyErr** | Float_t| energy error of the cluster-track combination |
| **Electron_eta** | Float_t| eta |
| **Electron_fsrPhotonIdx** | Short_t(index to Fsrphoton)| Index of the lowest-dR/ET2 among associated FSR photons |
| **Electron_genPartFlav** | UChar_t| Flavour of genParticle (DressedLeptons for electrons) for MC matching to status==1 electrons or photons: 1 = prompt electron (including gamma*->mu mu), 15 = electron from prompt tau, 22 = prompt photon (likely conversion), 5 = electron from b, 4 = electron from c, 3 = electron from light or unknown, 0 = unmatched |
| **Electron_genPartIdx** | Short_t(index to Genpart)| Index into genParticle list for MC matching to status==1 electrons or photons |
| **Electron_hoe** | Float_t| H over E |
| **Electron_ip3d** | Float_t| 3D impact parameter wrt first PV, in cm |
| **Electron_lostHits** | UChar_t| number of missing inner hits |
| **Electron_mass** | Float_t| mass |
| **Electron_mvaHZZIso** | Float_t| HZZ MVA Iso ID score |
| **Electron_passBDT** | Bool_t| pass H4l BDT cut |
| **Electron_passIso** | Bool_t| always True for electrons |
| **Electron_pdgId** | Int_t| PDG code assigned by the event reconstruction (not by MC truth) |
| **Electron_pfRelIso03FsrCorr** | Float_t| FSR-subtracted pfRelIso03 |
| **Electron_pfRelIso03_all** | Float_t| PF relative isolation dR=0.3, total (with rho*EA PU Winter22V1 corrections) |
| **Electron_pfRelIso03_chg** | Float_t| PF relative isolation dR=0.3, charged component |
| **Electron_phi** | Float_t| phi |
| **Electron_pt** | Float_t| pT (with scale/smearing corrections) |
| **Electron_r9** | Float_t| R9 of the supercluster, calculated with full 5x5 region |
| **Electron_scEtOverPt** | Float_t| (supercluster transverse energy)/pt-1 |
| **Electron_scaleDn_pt** | Float_t| scale uncertainty |
| **Electron_scaleUp_pt** | Float_t| scale uncertainty |
| **Electron_seedGain** | UChar_t| Gain of the seed crystal |
| **Electron_sieie** | Float_t| sigma_IetaIeta of the supercluster, calculated with full 5x5 region |
| **Electron_sip3d** | Float_t| 3D impact parameter significance wrt first PV, in cm |
| **Electron_smearDn_pt** | Float_t| smearing uncertainty |
| **Electron_smearUp_pt** | Float_t| smearing uncertainty |
| **Electron_svIdx** | Short_t(index to Sv)| index of matching secondary vertex |
| **Electron_tightCharge** | UChar_t| Tight charge criteria (0:none, 1:isGsfScPixChargeConsistent, 2:isGsfCtfScPixChargeConsistent) |
| **Electron_uncorrected_pt** | Float_t| original (uncorrected) pT |
| **nElectron** | Int_t| slimmedElectrons after basic selection (pt > 5 ) |

### <a id='fiddressedleps'></a>FidDressedLeps [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidDressedLeps_RelIso** | Float_t| FidDressedLeps_RelIso[nFidDressedLeps]/F |
| **FidDressedLeps_eta** | Float_t| FidDressedLeps_eta[nFidDressedLeps]/F |
| **FidDressedLeps_id** | Float_t| FidDressedLeps_id[nFidDressedLeps]/F |
| **FidDressedLeps_mass** | Float_t| FidDressedLeps_mass[nFidDressedLeps]/F |
| **FidDressedLeps_momid** | Float_t| FidDressedLeps_momid[nFidDressedLeps]/F |
| **FidDressedLeps_mommomid** | Float_t| FidDressedLeps_mommomid[nFidDressedLeps]/F |
| **FidDressedLeps_phi** | Float_t| FidDressedLeps_phi[nFidDressedLeps]/F |
| **FidDressedLeps_pt** | Float_t| FidDressedLeps_pt[nFidDressedLeps]/F |
| **nFidDressedLeps** | Int_t| gen dressed leps for fiducial analysis |

### <a id='fidz'></a>FidZ [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidZ_DauPdgId** | Int_t| FidZ decay flavour |
| **FidZ_MomPdgId** | Int_t| FidZ mother Id |
| **nFidZ** | Int_t| Zs made of FidDressedLeps |

### <a id='fidz1'></a>FidZ1 [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidZ1_mass** | Float_t| FidZ1_mass/F |

### <a id='fidz2'></a>FidZ2 [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidZ2_mass** | Float_t| FidZ2_mass/F |

### <a id='fidzz'></a>FidZZ [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidZZ_GenJetLeadingIdx** | Short_t(index to Genjetleading)| FidZZ_GenJetLeadingIdx/S |
| **FidZZ_GenJetSubleadingIdx** | Short_t(index to Genjetsubleading)| FidZZ_GenJetSubleadingIdx/S |
| **FidZZ_Phi** | Float_t| FidZZ_Phi/F |
| **FidZZ_Phi1** | Float_t| FidZZ_Phi1/F |
| **FidZZ_Z1l1Idx** | Short_t(index to Z1L1)| Index of 1st Z1 daughter in FidDressedLeps collection |
| **FidZZ_Z1l2Idx** | Short_t(index to Z1L2)| Index of 2nd Z1 daughter in FidDressedLeps collection |
| **FidZZ_Z2l1Idx** | Short_t(index to Z2L1)| Index of 1st Z2 daughter in FidDressedLeps collection |
| **FidZZ_Z2l2Idx** | Short_t(index to Z2L2)| Index of 2nd Z1 daughter in FidDressedLeps collection |
| **FidZZ_costheta1** | Float_t| FidZZ_costheta1/F |
| **FidZZ_costheta2** | Float_t| FidZZ_costheta2/F |
| **FidZZ_costhetastar** | Float_t| FidZZ_costhetastar/F |
| **FidZZ_eta** | Float_t| FidZZ_eta/F |
| **FidZZ_mass** | Float_t| mass of gen ZZ made with FidDressedLeps |
| **FidZZ_nCleanedGenJetsPt30** | Char_t| FidZZ_nCleanedGenJetsPt30/B |
| **FidZZ_phi** | Float_t| FidZZ_phi/F |
| **FidZZ_pt** | Float_t| FidZZ_pt/F |
| **FidZZ_rapidity** | Float_t| FidZZ_rapidity/F |

### <a id='flag'></a>Flag [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **Flag_BadChargedCandidateFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_BadChargedCandidateSummer16Filter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_BadPFMuonDzFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_BadPFMuonFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_BadPFMuonSummer16Filter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_CSCTightHalo2015Filter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_CSCTightHaloFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_CSCTightHaloTrkMuUnvetoFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_EcalDeadCellBoundaryEnergyFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_EcalDeadCellTriggerPrimitiveFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_HBHENoiseFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_HBHENoiseIsoFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_HcalStripHaloFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_JetVetoed** | Bool_t| Event veto flag from Jet Veto Map |
| **Flag_METFilters** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_chargedHadronTrackResolutionFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_ecalBadCalibFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_ecalLaserCorrFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_eeBadScFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_globalSuperTightHalo2016Filter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_globalTightHalo2016Filter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_goodVertices** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_hcalLaserEventFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_hfNoisyHitsFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_muonBadTrackFilter** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_trkPOGFilters** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_trkPOG_logErrorTooManyClusters** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_trkPOG_manystripclus53X** | Bool_t| Trigger/flag bit (process: PAT) |
| **Flag_trkPOG_toomanystripclus53X** | Bool_t| Trigger/flag bit (process: PAT) |

### <a id='fsrphoton'></a>FsrPhoton [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FsrPhoton_dROverEt2** | Float_t| deltaR to associated muon divided by photon et2 |
| **FsrPhoton_electronIdx** | Short_t(index to Electron)| index of associated electron |
| **FsrPhoton_eta** | Float_t| eta |
| **FsrPhoton_genFsrIdx** | Short_t(index to Genfsr)| index of GenPart matched to FSRPhoton (ie closest gen FSR of a lepton from Z decay) |
| **FsrPhoton_mass** | Float_t| FsrPhoton_mass[nFsrPhoton]/F |
| **FsrPhoton_muonIdx** | Short_t(index to Muon)| index of associated muon |
| **FsrPhoton_phi** | Float_t| phi |
| **FsrPhoton_pt** | Float_t| pt |
| **FsrPhoton_relIso03** | Float_t| relative isolation in a 0.3 cone without CHS |
| **nFsrPhoton** | Int_t| Final state radiation photons emitted by muons or electrons |

### <a id='gendressedlepton'></a>GenDressedLepton [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **GenDressedLepton_eta** | Float_t| eta |
| **GenDressedLepton_hasTauAnc** | Bool_t| true if Dressed lepton has a tau as ancestor |
| **GenDressedLepton_mass** | Float_t| mass |
| **GenDressedLepton_pdgId** | Int_t| PDG id |
| **GenDressedLepton_phi** | Float_t| phi |
| **GenDressedLepton_pt** | Float_t| pt |
| **nGenDressedLepton** | Int_t| Dressed leptons from Rivet-based ParticleLevelProducer |

### <a id='genjet'></a>GenJet [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **GenJet_eta** | Float_t| eta |
| **GenJet_hadronFlavour** | UChar_t| flavour from hadron ghost clustering |
| **GenJet_mass** | Float_t| mass |
| **GenJet_partonFlavour** | Short_t| flavour from parton matching |
| **GenJet_phi** | Float_t| phi |
| **GenJet_pt** | Float_t| pt |
| **nGenJet** | Int_t| slimmedGenJets, i.e. ak4 Jets made with visible genparticles |

### <a id='genpart'></a>GenPart [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **GenPart_eta** | Float_t| eta |
| **GenPart_genPartIdxMother** | Short_t(index to Genpart)| index of the mother particle |
| **GenPart_mass** | Float_t| Mass stored for all particles with the exception of quarks (except top), leptons/neutrinos, photons with mass < 1 GeV, gluons, pi0(111), pi+(211), D0(421), and D+(411). For these particles, you can lookup the value from PDG. |
| **GenPart_pdgId** | Int_t| PDG id |
| **GenPart_phi** | Float_t| phi |
| **GenPart_pt** | Float_t| pt |
| **GenPart_status** | Int_t| Particle status. 1=stable |
| **GenPart_statusFlags** | UShort_t| gen status flags stored bitwise, bits are: 0 : isPrompt, 1 : isDecayedLeptonHadron, 2 : isTauDecayProduct, 3 : isPromptTauDecayProduct, 4 : isDirectTauDecayProduct, 5 : isDirectPromptTauDecayProduct, 6 : isDirectHadronDecayProduct, 7 : isHardProcess, 8 : fromHardProcess, 9 : isHardProcessTauDecayProduct, 10 : isDirectHardProcessTauDecayProduct, 11 : fromHardProcessBeforeFSR, 12 : isFirstCopy, 13 : isLastCopy, 14 : isLastCopyBeforeFSR,  |
| **nGenPart** | Int_t| interesting gen particles  |

### <a id='genzz'></a>GenZZ [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **GenZZ_FinalState** | Int_t| product of pdgId of the four gen leptons from ZZ decay |
| **GenZZ_Z1l1Idx** | Short_t(index to Z1L1)| index of the 1st gen lepton from ZZ decay in the GenPart collection (pre-FSR) |
| **GenZZ_Z1l2Idx** | Short_t(index to Z1L2)| index of the 2nd gen lepton from ZZ decay in the GenPart collection (pre-FSR) |
| **GenZZ_Z2l1Idx** | Short_t(index to Z2L1)| index of the 3rd gen lepton from ZZ decay in the GenPart collection (pre-FSR) |
| **GenZZ_Z2l2Idx** | Short_t(index to Z2L2)| index of the 4th gen lepton from ZZ decay in the GenPart collection (pre-FSR) |
| **GenZZ_mass** | Float_t| mass of the 4l system (pre-FSR) |

### <a id='generator'></a>Generator [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **Generator_weight** | Float_t| MC generator weight |

### <a id='hlt'></a>HLT [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **HLT_passZZ4l** | Bool_t| pass ZZ triggers (with PD precedence vetos) |
| **HLT_passZZ4lEle** | Bool_t| pass ZZ Ele triggers |
| **HLT_passZZ4lMu** | Bool_t| pass ZZ Muon triggers |
| **HLT_passZZ4lMuEle** | Bool_t| pass ZZ MuEle triggers |

### <a id='htxs'></a>HTXS [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **HTXS_Higgs_pt** | Float_t| pt of the Higgs boson as identified in HTXS |
| **HTXS_Higgs_y** | Float_t| rapidity of the Higgs boson as identified in HTXS |
| **HTXS_njets25** | UChar_t| number of jets with pt>25 GeV as identified in HTXS |
| **HTXS_njets30** | UChar_t| number of jets with pt>30 GeV as identified in HTXS |
| **HTXS_stage1_1_cat_pTjet25GeV** | Int_t| HTXS stage-1.1 category(jet pt>25 GeV) |
| **HTXS_stage1_1_cat_pTjet30GeV** | Int_t| HTXS stage-1.1 category(jet pt>30 GeV) |
| **HTXS_stage1_1_fine_cat_pTjet25GeV** | Int_t| HTXS stage-1.1-fine category(jet pt>25 GeV) |
| **HTXS_stage1_1_fine_cat_pTjet30GeV** | Int_t| HTXS stage-1.1-fine category(jet pt>30 GeV) |
| **HTXS_stage1_2_cat_pTjet25GeV** | Int_t| HTXS stage-1.2 category(jet pt>25 GeV) |
| **HTXS_stage1_2_cat_pTjet30GeV** | Int_t| HTXS stage-1.2 category(jet pt>30 GeV) |
| **HTXS_stage1_2_fine_cat_pTjet25GeV** | Int_t| HTXS stage-1.2-fine category(jet pt>25 GeV) |
| **HTXS_stage1_2_fine_cat_pTjet30GeV** | Int_t| HTXS stage-1.2-fine category(jet pt>30 GeV) |
| **HTXS_stage_0** | Int_t| HTXS stage-0 category |
| **HTXS_stage_1_pTjet25** | Int_t| HTXS stage-1 category (jet pt>25 GeV) |
| **HTXS_stage_1_pTjet30** | Int_t| HTXS stage-1 category (jet pt>30 GeV) |

### <a id='jet'></a>Jet [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **Jet_Absolute_2022EE_ScaleDn_mass** | Float_t| Jet_Absolute_2022EE_ScaleDn_mass[nJet]/F |
| **Jet_Absolute_2022EE_ScaleDn_pt** | Float_t| Jet_Absolute_2022EE_ScaleDn_pt[nJet]/F |
| **Jet_Absolute_2022EE_ScaleUp_mass** | Float_t| Jet_Absolute_2022EE_ScaleUp_mass[nJet]/F |
| **Jet_Absolute_2022EE_ScaleUp_pt** | Float_t| Jet_Absolute_2022EE_ScaleUp_pt[nJet]/F |
| **Jet_Absolute_ScaleDn_mass** | Float_t| Jet_Absolute_ScaleDn_mass[nJet]/F |
| **Jet_Absolute_ScaleDn_pt** | Float_t| Jet_Absolute_ScaleDn_pt[nJet]/F |
| **Jet_Absolute_ScaleUp_mass** | Float_t| Jet_Absolute_ScaleUp_mass[nJet]/F |
| **Jet_Absolute_ScaleUp_pt** | Float_t| Jet_Absolute_ScaleUp_pt[nJet]/F |
| **Jet_BBEC1_2022EE_ScaleDn_mass** | Float_t| Jet_BBEC1_2022EE_ScaleDn_mass[nJet]/F |
| **Jet_BBEC1_2022EE_ScaleDn_pt** | Float_t| Jet_BBEC1_2022EE_ScaleDn_pt[nJet]/F |
| **Jet_BBEC1_2022EE_ScaleUp_mass** | Float_t| Jet_BBEC1_2022EE_ScaleUp_mass[nJet]/F |
| **Jet_BBEC1_2022EE_ScaleUp_pt** | Float_t| Jet_BBEC1_2022EE_ScaleUp_pt[nJet]/F |
| **Jet_BBEC1_ScaleDn_mass** | Float_t| Jet_BBEC1_ScaleDn_mass[nJet]/F |
| **Jet_BBEC1_ScaleDn_pt** | Float_t| Jet_BBEC1_ScaleDn_pt[nJet]/F |
| **Jet_BBEC1_ScaleUp_mass** | Float_t| Jet_BBEC1_ScaleUp_mass[nJet]/F |
| **Jet_BBEC1_ScaleUp_pt** | Float_t| Jet_BBEC1_ScaleUp_pt[nJet]/F |
| **Jet_EC2_2022EE_ScaleDn_mass** | Float_t| Jet_EC2_2022EE_ScaleDn_mass[nJet]/F |
| **Jet_EC2_2022EE_ScaleDn_pt** | Float_t| Jet_EC2_2022EE_ScaleDn_pt[nJet]/F |
| **Jet_EC2_2022EE_ScaleUp_mass** | Float_t| Jet_EC2_2022EE_ScaleUp_mass[nJet]/F |
| **Jet_EC2_2022EE_ScaleUp_pt** | Float_t| Jet_EC2_2022EE_ScaleUp_pt[nJet]/F |
| **Jet_EC2_ScaleDn_mass** | Float_t| Jet_EC2_ScaleDn_mass[nJet]/F |
| **Jet_EC2_ScaleDn_pt** | Float_t| Jet_EC2_ScaleDn_pt[nJet]/F |
| **Jet_EC2_ScaleUp_mass** | Float_t| Jet_EC2_ScaleUp_mass[nJet]/F |
| **Jet_EC2_ScaleUp_pt** | Float_t| Jet_EC2_ScaleUp_pt[nJet]/F |
| **Jet_FlavorQCD_ScaleDn_mass** | Float_t| Jet_FlavorQCD_ScaleDn_mass[nJet]/F |
| **Jet_FlavorQCD_ScaleDn_pt** | Float_t| Jet_FlavorQCD_ScaleDn_pt[nJet]/F |
| **Jet_FlavorQCD_ScaleUp_mass** | Float_t| Jet_FlavorQCD_ScaleUp_mass[nJet]/F |
| **Jet_FlavorQCD_ScaleUp_pt** | Float_t| Jet_FlavorQCD_ScaleUp_pt[nJet]/F |
| **Jet_HF_2022EE_ScaleDn_mass** | Float_t| Jet_HF_2022EE_ScaleDn_mass[nJet]/F |
| **Jet_HF_2022EE_ScaleDn_pt** | Float_t| Jet_HF_2022EE_ScaleDn_pt[nJet]/F |
| **Jet_HF_2022EE_ScaleUp_mass** | Float_t| Jet_HF_2022EE_ScaleUp_mass[nJet]/F |
| **Jet_HF_2022EE_ScaleUp_pt** | Float_t| Jet_HF_2022EE_ScaleUp_pt[nJet]/F |
| **Jet_HF_ScaleDn_mass** | Float_t| Jet_HF_ScaleDn_mass[nJet]/F |
| **Jet_HF_ScaleDn_pt** | Float_t| Jet_HF_ScaleDn_pt[nJet]/F |
| **Jet_HF_ScaleUp_mass** | Float_t| Jet_HF_ScaleUp_mass[nJet]/F |
| **Jet_HF_ScaleUp_pt** | Float_t| Jet_HF_ScaleUp_pt[nJet]/F |
| **Jet_RelativeBal_ScaleDn_mass** | Float_t| Jet_RelativeBal_ScaleDn_mass[nJet]/F |
| **Jet_RelativeBal_ScaleDn_pt** | Float_t| Jet_RelativeBal_ScaleDn_pt[nJet]/F |
| **Jet_RelativeBal_ScaleUp_mass** | Float_t| Jet_RelativeBal_ScaleUp_mass[nJet]/F |
| **Jet_RelativeBal_ScaleUp_pt** | Float_t| Jet_RelativeBal_ScaleUp_pt[nJet]/F |
| **Jet_RelativeSample_2022EE_ScaleDn_mass** | Float_t| Jet_RelativeSample_2022EE_ScaleDn_mass[nJet]/F |
| **Jet_RelativeSample_2022EE_ScaleDn_pt** | Float_t| Jet_RelativeSample_2022EE_ScaleDn_pt[nJet]/F |
| **Jet_RelativeSample_2022EE_ScaleUp_mass** | Float_t| Jet_RelativeSample_2022EE_ScaleUp_mass[nJet]/F |
| **Jet_RelativeSample_2022EE_ScaleUp_pt** | Float_t| Jet_RelativeSample_2022EE_ScaleUp_pt[nJet]/F |
| **Jet_ZZId** | Bool_t| jet passes ID criteria |
| **Jet_ZZLepEF** | Float_t| Fraction of jet pt carried by the vetoing leptons or FSR photons |
| **Jet_ZZMask** | UChar_t| jet is vetoed by selected leptons or FSR photons. Bit array: bit 0=any P lep, 1=F in ZL, 2=F in SS CR, 3=F in 2P2F, 4=F in 3P1F |
| **Jet_area** | Float_t| jet catchment area, for JECs |
| **Jet_btagDeepFlavB** | Float_t| DeepJet b+bb+lepb tag discriminator |
| **Jet_btagPNetB** | Float_t| ParticleNet b vs. udscg |
| **Jet_btagRobustParTAK4B** | Float_t| RobustParTAK4 b+bb+lepb tag discriminator |
| **Jet_chEmEF** | Float_t| charged Electromagnetic Energy Fraction |
| **Jet_chHEF** | Float_t| charged Hadron Energy Fraction |
| **Jet_correlatedDn_btagSF** | Float_t| B-tagging scale factor for the jet, down variation, correlated |
| **Jet_correlatedDn_isBtaggedwithSF** | Bool_t| Whether the jet is b-tagged according to the particleNet tagger, after applying SF down variation, correlated |
| **Jet_correlatedUp_btagSF** | Float_t| B-tagging scale factor for the jet, up variation, correlated |
| **Jet_correlatedUp_isBtaggedwithSF** | Bool_t| Whether the jet is b-tagged according to the particleNet tagger, after applying SF up variation, correlated |
| **Jet_electronIdx1** | Short_t(index to Electron)| index of first matching electron |
| **Jet_electronIdx2** | Short_t(index to Electron)| index of second matching electron |
| **Jet_eta** | Float_t| eta |
| **Jet_genJetIdx** | Short_t(index to Genjet)| index of matched gen jet |
| **Jet_hadronFlavour** | UChar_t| flavour from hadron ghost clustering |
| **Jet_isBtagged** | Bool_t| Whether the jet is b-tagged according to the particleNet tagger |
| **Jet_isBtaggedwithSF** | Bool_t| Whether the jet is b-tagged according to the particleNet tagger, after applying SF |
| **Jet_jetId** | UChar_t| Jet ID flag: bit2 is tight, bit3 is tightLepVeto (updated according to JME recipe) |
| **Jet_mass** | Float_t| mass (with JES/JER corrections) |
| **Jet_muEF** | Float_t| muon Energy Fraction |
| **Jet_muonIdx1** | Short_t(index to Muon)| index of first matching muon |
| **Jet_muonIdx2** | Short_t(index to Muon)| index of second matching muon |
| **Jet_nConstituents** | UChar_t| Number of particles in the jet |
| **Jet_nElectrons** | UChar_t| number of electrons in the jet |
| **Jet_nMuons** | UChar_t| number of muons in the jet |
| **Jet_nSVs** | UChar_t| number of secondary vertices in the jet |
| **Jet_neEmEF** | Float_t| neutral Electromagnetic Energy Fraction |
| **Jet_neHEF** | Float_t| neutral Hadron Energy Fraction |
| **Jet_partonFlavour** | Short_t| flavour from parton matching |
| **Jet_phi** | Float_t| phi |
| **Jet_pt** | Float_t| pT (with JES/JER corrections) |
| **Jet_ptThreshold** | Float_t| pT threshold applied to the jet for counting nCleanedJetsPt30, etc. |
| **Jet_rawFactor** | Float_t| 1 - Factor to get back to raw pT |
| **Jet_smearDn_mass** | Float_t| smearing uncertainty |
| **Jet_smearDn_pt** | Float_t| smearing uncertainty |
| **Jet_smearUp_mass** | Float_t| smearing uncertainty |
| **Jet_smearUp_pt** | Float_t| smearing uncertainty |
| **Jet_svIdx1** | Short_t(index to Sv)| index of first matching secondary vertex |
| **Jet_svIdx2** | Short_t(index to Sv)| index of second matching secondary vertex |
| **Jet_uncorrected_mass** | Float_t| original (uncorrected) mass |
| **Jet_uncorrected_pt** | Float_t| original (uncorrected) pT |
| **Jet_uncorrelatedDn_btagSF** | Float_t| B-tagging scale factor for the jet, down variation, uncorrelated |
| **Jet_uncorrelatedDn_isBtaggedwithSF** | Bool_t| Whether the jet is b-tagged according to the particleNet tagger, after applying SF down variation, uncorrelated |
| **Jet_uncorrelatedUp_btagSF** | Float_t| B-tagging scale factor for the jet, up variation, uncorrelated |
| **Jet_uncorrelatedUp_isBtaggedwithSF** | Bool_t| Whether the jet is b-tagged according to the particleNet tagger, after applying SF up variation, uncorrelated |
| **nJet** | Int_t| slimmedJetsPuppi, i.e. ak4 PFJets Puppi with JECs applied, after basic selection (pt > 15) |

### <a id='jetleadingidx'></a>JetLeadingIdx [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **JetLeadingIdx** | Short_t(index to Jetleading)| index of leading jet after cleaning |

### <a id='jetsubleadingidx'></a>JetSubleadingIdx [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **JetSubleadingIdx** | Short_t(index to Jetsubleading)| index of subleading jet after cleaning |

### <a id='lhemela'></a>LHEMela [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEMela_P_GG_SIG_ghg2_1_ghz1_1_JHUGen_P_Constant** | Float_t| User-defined LHE-level probability |
| **LHEMela_Phi** | Float_t| In the Higgs" rest frame, phi is the angle between the planes formed by the decay products of the two Z bosons. |
| **LHEMela_Phi1** | Float_t| In the Higgs" rest frame, phi_1 is the angle between the decay plane of Z1 and the beamline. |
| **LHEMela_ZZmass** | Float_t| Generated m4l at LHE level. |
| **LHEMela_costheta1** | Float_t| In the Higgs" rest frame, theta_1 is the angle between the momentum of Z1 and the momentum of one of its decay products. |
| **LHEMela_costheta2** | Float_t| In the Higgs" rest frame, theta_2 is the angle between the momentum of Z2 and the momentum of one of its decay products. |
| **LHEMela_costhetastar** | Float_t| In the Higgs" rest frame, theta_star is the angle between the beamline and the momentum of one of the Higgs" decay products. |

### <a id='lhepart'></a>LHEPart [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEPart_eta** | Float_t| Pseodorapidity of LHE particles |
| **LHEPart_incomingpz** | Float_t| Pz of incoming LHE particles |
| **LHEPart_mass** | Float_t| Mass of LHE particles |
| **LHEPart_pdgId** | Int_t| PDG ID of LHE particles |
| **LHEPart_phi** | Float_t| Phi of LHE particles |
| **LHEPart_pt** | Float_t| Pt of LHE particles |
| **LHEPart_spin** | Int_t| Spin of LHE particles |
| **LHEPart_status** | Int_t| LHE particle status; -1:incoming, 1:outgoing |
| **nLHEPart** | Int_t|  |

### <a id='lhepdfweight'></a>LHEPdfWeight [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEPdfWeight** | Float_t| LHE pdf variation weights (w_var / w_nominal) for LHA IDs 325300 - 325402 |
| **nLHEPdfWeight** | Int_t|  |

### <a id='lhereweightingweight'></a>LHEReweightingWeight [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEReweightingWeight** | Float_t|  |
| **nLHEReweightingWeight** | Int_t|  |

### <a id='lhescaleweight'></a>LHEScaleWeight [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEScaleWeight** | Float_t| LHE scale variation weights (w_var / w_nominal); [0] is renscfact=0.5d0 facscfact=0.5d0 ; [1] is renscfact=0.5d0 facscfact=1d0 ; [2] is renscfact=0.5d0 facscfact=2d0 ; [3] is renscfact=1d0 facscfact=0.5d0 ; [4] is renscfact=1d0 facscfact=1d0 ; [5] is renscfact=1d0 facscfact=2d0 ; [6] is renscfact=2d0 facscfact=0.5d0 ; [7] is renscfact=2d0 facscfact=1d0 ; [8] is renscfact=2d0 facscfact=2d0  |
| **nLHEScaleWeight** | Int_t|  |

### <a id='lepton'></a>Lepton [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **Lepton_ZZFullSel** | Int_t| pass H4l full SR selection (FullID + isolation) |
| **Lepton_ZZRelaxedId** | Int_t| pass H4l relaxed ID including SIP (base for SS and OS CRs) |
| **Lepton_eta** | Float_t| eta |
| **Lepton_fsrPhotonIdx** | Short_t(index to Fsrphoton)| Index of the lowest-dR/ET2 among associated FSR photons |
| **Lepton_mass** | Float_t| mass |
| **Lepton_pdgId** | Int_t| PDG code assigned by the event reconstruction (not by MC truth) |
| **Lepton_phi** | Float_t| phi |
| **Lepton_pt** | Float_t| pt |
| **nLepton** | Int_t| Merged Electron + Muon collection |

### <a id='met'></a>MET [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **MET_pt** | Float_t| pt |

### <a id='muon'></a>Muon [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **Muon_ZZFullId** | Bool_t| pass H4l full ID selection |
| **Muon_ZZFullSel** | Bool_t| pass H4l full SR selection (FullID + isolation) |
| **Muon_ZZFullSelNoSIP** | Bool_t| pass H4l full ID without SIP (base for CR SIP  method) |
| **Muon_ZZRelaxedId** | Bool_t| pass H4l relaxed ID including SIP (base for SS and OS CRs) |
| **Muon_ZZRelaxedIdNoSIP** | Bool_t| pass H4l relaxed ID without SIP (widest subset of cuts commont to all CRs) |
| **Muon_bsConstrainedChi2** | Float_t| chi2 of beamspot constraint |
| **Muon_bsConstrainedPt** | Float_t| pT with beamspot constraint |
| **Muon_bsConstrainedPtErr** | Float_t| pT error with beamspot constraint  |
| **Muon_charge** | Int_t| electric charge |
| **Muon_dataMC** | Float_t| data/MC correction |
| **Muon_dataMCUnc** | Float_t| data/MC correction relative uncertainty |
| **Muon_dxy** | Float_t| dxy (with sign) wrt first PV, in cm |
| **Muon_dxyErr** | Float_t| dxy uncertainty, in cm |
| **Muon_dxybs** | Float_t| dxy (with sign) wrt the beam spot, in cm |
| **Muon_dz** | Float_t| dz (with sign) wrt first PV, in cm |
| **Muon_dzErr** | Float_t| dz uncertainty, in cm |
| **Muon_eta** | Float_t| eta |
| **Muon_fsrPhotonIdx** | Short_t(index to Fsrphoton)| Index of the lowest-dR/ET2 among associated FSR photons |
| **Muon_genPartFlav** | UChar_t| Flavour of genParticle (DressedLeptons for electrons) for MC matching to status==1 muons: 1 = prompt muon (including gamma*->mu mu), 15 = muon from prompt tau, 5 = muon from b, 4 = muon from c, 3 = muon from light or unknown, 0 = unmatched |
| **Muon_genPartIdx** | Short_t(index to Genpart)| Index into genParticle list for MC matching to status==1 muons |
| **Muon_highPtId** | UChar_t| high-pT cut-based ID (1 = tracker high pT, 2 = global high pT, which includes tracker high pT) |
| **Muon_highPurity** | Bool_t| inner track is high purity |
| **Muon_inTimeMuon** | Bool_t| inTimeMuon ID |
| **Muon_ip3d** | Float_t| 3D impact parameter wrt first PV, in cm |
| **Muon_isGlobal** | Bool_t| muon is global muon |
| **Muon_isPFcand** | Bool_t| muon is PF candidate |
| **Muon_isStandalone** | Bool_t| muon is a standalone muon |
| **Muon_isTracker** | Bool_t| muon is tracker muon |
| **Muon_looseId** | Bool_t| muon is loose muon |
| **Muon_mass** | Float_t| mass |
| **Muon_mvaLowPt** | Float_t| Low pt muon ID score |
| **Muon_nStations** | UChar_t| number of matched stations with default arbitration (segment & track) |
| **Muon_nTrackerLayers** | UChar_t| number of layers in the tracker |
| **Muon_passID** | Bool_t| pass H4l muon ID |
| **Muon_passIso** | Bool_t| Pass ZZ isolation cut |
| **Muon_pdgId** | Int_t| PDG code assigned by the event reconstruction (not by MC truth) |
| **Muon_pfRelIso03FsrCorr** | Float_t| FSR-subtracted pfRelIso03 |
| **Muon_pfRelIso03_all** | Float_t| PF relative isolation dR=0.3, total (deltaBeta corrections) |
| **Muon_pfRelIso03_chg** | Float_t| PF relative isolation dR=0.3, charged component |
| **Muon_phi** | Float_t| phi |
| **Muon_pt** | Float_t| pT (with scale/smearing corrections) |
| **Muon_ptErr** | Float_t| ptError of the muon track |
| **Muon_scaleDn_pt** | Float_t| scale uncertainty |
| **Muon_scaleUp_pt** | Float_t| scale uncertainty |
| **Muon_segmentComp** | Float_t| muon segment compatibility |
| **Muon_sip3d** | Float_t| 3D impact parameter significance wrt first PV |
| **Muon_smearDn_pt** | Float_t| smearing uncertainty |
| **Muon_smearUp_pt** | Float_t| smearing uncertainty |
| **Muon_svIdx** | Short_t(index to Sv)| index of matching secondary vertex |
| **Muon_uncorrected_pt** | Float_t| original (uncorrected) pT |
| **nMuon** | Int_t| slimmedMuons after basic selection (pt > 15 \|\| (pt > 3 && (passed("CutBasedIdLoose") \|\| passed("SoftCutBasedId") \|\| passed("SoftMvaId") \|\| passed("CutBasedIdGlobalHighPt") \|\| passed("CutBasedIdTrkHighPt")))) |

### <a id='psweight'></a>PSWeight [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **PSWeight** | Float_t| PS weights (w_var / w_nominal);   [0] is ISR=2 FSR=1; [1] is ISR=1 FSR=2[2] is ISR=0.5 FSR=1; [3] is ISR=1 FSR=0.5; |
| **nPSWeight** | Int_t|  |

### <a id='pileup'></a>Pileup [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **Pileup_gpudensity** | Float_t| Generator-level PU vertices / mm |
| **Pileup_nPU** | Int_t| the number of pileup interactions that have been added to the event in the current bunch crossing |
| **Pileup_nTrueInt** | Float_t| the true mean number of the poisson distribution for this event from which the number of interactions each bunch crossing has been sampled |
| **Pileup_pudensity** | Float_t| PU vertices / mm |
| **Pileup_sumEOOT** | Int_t| number of early out of time pileup |
| **Pileup_sumLOOT** | Int_t| number of late out of time pileup |

### <a id='zcand'></a>ZCand [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **ZCand_eta** | Float_t| ZCand_eta[nZCand]/F |
| **ZCand_flav** | Int_t| Product of the pdgIds of the 2 daughters |
| **ZCand_fsr1Idx** | Short_t(index to Fsr1)| index of FSR associated to l1 (-1 if none) |
| **ZCand_fsr2Idx** | Short_t(index to Fsr2)| index of FSR associated to l2 (-1 if none) |
| **ZCand_l1Idx** | Short_t(index to L1)| index of 1st daughter in Electron+Muon merged collection |
| **ZCand_l2Idx** | Short_t(index to L2)| index of 2nd daughter in Electron+Muon merged collection |
| **ZCand_mass** | Float_t| mass |
| **ZCand_phi** | Float_t| ZCand_phi[nZCand]/F |
| **ZCand_pt** | Float_t| ZCand_pt[nZCand]/F |
| **ZCand_rapidity** | Float_t| ZCand_rapidity[nZCand]/F |
| **nZCand** | Int_t| Z candidates passing the full H4l selection |

### <a id='zlcand'></a>ZLCand [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **ZLCand_lepIdx** | Short_t(index to Lep)| Index of extra lep for the ZL CR |

### <a id='zllcand'></a>ZLLCand [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **ZLLCand_KD** | Float_t| ZLLCand_KD[nZLLCand]/F |
| **ZLLCand_P_GG_SIG_ghg2_1_ghz1_1_JHUGen** | Float_t| p_GG_SIG_ghg2_1_ghz1_1_JHUGen probability for KD |
| **ZLLCand_P_QQB_BKG_MCFM** | Float_t| p_QQB_BKG_MCFM probability for Kinematic discriminant |
| **ZLLCand_P_m4l_BKG** | Float_t| User-defined Reco-level probability |
| **ZLLCand_P_m4l_BKG_ScaleDown** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Scale uncertainties down |
| **ZLLCand_P_m4l_BKG_ScaleUp** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Scale uncertainties up |
| **ZLLCand_P_m4l_BKG_SystDown** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Systematic uncertainties down |
| **ZLLCand_P_m4l_BKG_SystUp** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Systematic uncertainties up |
| **ZLLCand_P_m4l_SIG** | Float_t| User-defined Reco-level probability |
| **ZLLCand_P_m4l_SIG_ScaleDown** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Scale uncertainties down |
| **ZLLCand_P_m4l_SIG_ScaleUp** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Scale uncertainties up |
| **ZLLCand_P_m4l_SIG_SystDown** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Systematic uncertainties down |
| **ZLLCand_P_m4l_SIG_SystUp** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Systematic uncertainties up |
| **ZLLCand_Phi** | Float_t| ZLLCand_Phi[nZLLCand]/F |
| **ZLLCand_Phi1** | Float_t| ZLLCand_Phi1[nZLLCand]/F |
| **ZLLCand_Z1flav** | Int_t| ZLLCand_Z1flav[nZLLCand]/I |
| **ZLLCand_Z1l1Idx** | Short_t(index to Z1L1)| ZLLCand_Z1l1Idx[nZLLCand]/S |
| **ZLLCand_Z1l2Idx** | Short_t(index to Z1L2)| ZLLCand_Z1l2Idx[nZLLCand]/S |
| **ZLLCand_Z1mass** | Float_t| ZLLCand_Z1mass[nZLLCand]/F |
| **ZLLCand_Z2flav** | Int_t| ZLLCand_Z2flav[nZLLCand]/I |
| **ZLLCand_Z2l1Idx** | Short_t(index to Z2L1)| ZLLCand_Z2l1Idx[nZLLCand]/S |
| **ZLLCand_Z2l2Idx** | Short_t(index to Z2L2)| ZLLCand_Z2l2Idx[nZLLCand]/S |
| **ZLLCand_Z2mass** | Float_t| ZLLCand_Z2mass[nZLLCand]/F |
| **ZLLCand_costheta1** | Float_t| ZLLCand_costheta1[nZLLCand]/F |
| **ZLLCand_costheta2** | Float_t| ZLLCand_costheta2[nZLLCand]/F |
| **ZLLCand_costhetastar** | Float_t| ZLLCand_costhetastar[nZLLCand]/F |
| **ZLLCand_dataMCWeight** | Float_t| data/MC efficiency correction weight |
| **ZLLCand_eta** | Float_t| ZLLCand_eta[nZLLCand]/F |
| **ZLLCand_extraLep1Idx** | Short_t(index to Extralep1)| index of the first extra lepton (ordered by descending pT) |
| **ZLLCand_extraLep2Idx** | Short_t(index to Extralep2)| index of the second extra lepton (ordered by descending pT) |
| **ZLLCand_mass** | Float_t| ZLLCand_mass[nZLLCand]/F |
| **ZLLCand_massPreFSR** | Float_t| ZLLCand_massPreFSR[nZLLCand]/F |
| **ZLLCand_nExtraLep** | Int_t| number of extra leptons passing H4l full sel |
| **ZLLCand_nExtraZ** | Int_t| number of extra Zs passing H4l full sel |
| **ZLLCand_phi** | Float_t| ZLLCand_phi[nZLLCand]/F |
| **ZLLCand_pt** | Float_t| ZLLCand_pt[nZLLCand]/F |
| **ZLLCand_rapidity** | Float_t| ZLLCand_rapidity[nZLLCand]/F |
| **nZLLCand** | Int_t| Z+LL control region candidates |

### <a id='zllbest2p2fidx'></a>ZLLbest2P2FIdx [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **ZLLbest2P2FIdx** | Short_t(index to Zllbest2P2F)| best candidate for the 2P2F CR |

### <a id='zllbest3p1fidx'></a>ZLLbest3P1FIdx [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **ZLLbest3P1FIdx** | Short_t(index to Zllbest3P1F)| best candidate for the 3P1F CR |

### <a id='zllbestssidx'></a>ZLLbestSSIdx [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **ZLLbestSSIdx** | Short_t(index to Zllbestss)| best candidate for the SS CR |

### <a id='zzcand'></a>ZZCand [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **ZZCand_KD** | Float_t| Kinematic discriminant for the choice of best candidate |
| **ZZCand_P_GG_SIG_ghg2_1_ghz1_1_JHUGen** | Float_t| p_GG_SIG_ghg2_1_ghz1_1_JHUGen probability for KD |
| **ZZCand_P_QQB_BKG_MCFM** | Float_t| p_QQB_BKG_MCFM probability for Kinematic discriminant |
| **ZZCand_P_m4l_BKG** | Float_t| User-defined Reco-level probability |
| **ZZCand_P_m4l_BKG_ScaleDown** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Scale uncertainties down |
| **ZZCand_P_m4l_BKG_ScaleUp** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Scale uncertainties up |
| **ZZCand_P_m4l_BKG_SystDown** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Systematic uncertainties down |
| **ZZCand_P_m4l_BKG_SystUp** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Systematic uncertainties up |
| **ZZCand_P_m4l_SIG** | Float_t| User-defined Reco-level probability |
| **ZZCand_P_m4l_SIG_ScaleDown** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Scale uncertainties down |
| **ZZCand_P_m4l_SIG_ScaleUp** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Scale uncertainties up |
| **ZZCand_P_m4l_SIG_SystDown** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Systematic uncertainties down |
| **ZZCand_P_m4l_SIG_SystUp** | Float_t| User-defined {self.ModuleContext}-level m4l probability with Systematic uncertainties up |
| **ZZCand_Phi** | Float_t| ZZCand_Phi[nZZCand]/F |
| **ZZCand_Phi1** | Float_t| ZZCand_Phi1[nZZCand]/F |
| **ZZCand_Z1flav** | Int_t| Product of the pdgIds of the 2 Z1 daughters |
| **ZZCand_Z1l1Idx** | Short_t(index to Z1L1)| Index of 1st Z1 daughter in the Electron+Muon merged collection |
| **ZZCand_Z1l2Idx** | Short_t(index to Z1L2)| Index of 2nd Z1 daughter in the Electron+Muon merged collection |
| **ZZCand_Z1mass** | Float_t| Z1 mass |
| **ZZCand_Z2flav** | Int_t| Product of the pdgIds of the 2 Z2 daughters |
| **ZZCand_Z2l1Idx** | Short_t(index to Z2L1)| Index of 1st Z2 daughter in the Electron+Muon merged collection |
| **ZZCand_Z2l2Idx** | Short_t(index to Z2L2)| Index of 2nd Z2 daughter in the Electron+Muon merged collection |
| **ZZCand_Z2mass** | Float_t| Z2 mass |
| **ZZCand_Z2sumpt** | Float_t| sum of Z2 daughter pts (used in the choice of best candidate) |
| **ZZCand_costheta1** | Float_t| ZZCand_costheta1[nZZCand]/F |
| **ZZCand_costheta2** | Float_t| ZZCand_costheta2[nZZCand]/F |
| **ZZCand_costhetastar** | Float_t| ZZCand_costhetastar[nZZCand]/F |
| **ZZCand_dataMCWeight** | Float_t| data/MC efficiency correction weight |
| **ZZCand_escaleDn_mass** | Float_t| mass, ele scale dn var |
| **ZZCand_escaleUp_mass** | Float_t| mass, ele scale up var |
| **ZZCand_esmearDn_mass** | Float_t| mass, ele scale dn var |
| **ZZCand_esmearUp_mass** | Float_t| mass, ele scale up var |
| **ZZCand_eta** | Float_t| ZZCand_eta[nZZCand]/F |
| **ZZCand_extraLep1Idx** | Short_t(index to Extralep1)| index of the first extra lepton (ordered by descending pT) |
| **ZZCand_extraLep2Idx** | Short_t(index to Extralep2)| index of the second extra lepton (ordered by descending pT) |
| **ZZCand_mass** | Float_t| mass |
| **ZZCand_massPreFSR** | Float_t| mass without FSR photons |
| **ZZCand_muscaleDn_mass** | Float_t| mass, mu scale dn var |
| **ZZCand_muscaleUp_mass** | Float_t| mass, mu scale up var |
| **ZZCand_musmearDn_mass** | Float_t| mass, mu scale dn var |
| **ZZCand_musmearUp_mass** | Float_t| mass, mu scale up var |
| **ZZCand_nExtraLep** | Int_t| number of extra leptons passing H4l full sel |
| **ZZCand_nExtraZ** | Int_t| number of extra Zs passing H4l full sel |
| **ZZCand_phi** | Float_t| ZZCand_phi[nZZCand]/F |
| **ZZCand_pt** | Float_t| ZZCand_pt[nZZCand]/F |
| **ZZCand_rapidity** | Float_t| ZZCand_rapidity[nZZCand]/F |
| **nZZCand** | Int_t| ZZ candidates passing the full H4l selection |

### <a id='bestcandidx'></a>bestCandIdx [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **bestCandIdx** | Short_t(index to Bestcand)| Index of seleced ZZCand candidate in the event |

### <a id='bestz'></a>bestZ [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **bestZ_dataMCWeight** | Float_t| data/MC efficiency correction weight for best Z in the event |

### <a id='bestzidx'></a>bestZIdx [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **bestZIdx** | Short_t(index to Bestz)| Best Z in the event (mass closest to mZ) |

### <a id='event'></a>event [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **event** | ULong64_t| event/l |

### <a id='genweight'></a>genWeight [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **genWeight** | Float_t| generator weight |

### <a id='ggh'></a>ggH [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **ggH_NNLOPS_Weight** | Float_t| Reweighting for ggH as a function of njets and pT |

### <a id='luminosityblock'></a>luminosityBlock [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **luminosityBlock** | UInt_t| luminosityBlock/i |

### <a id='ncleanedjetspt30'></a>nCleanedJetsPt30 [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **nCleanedJetsPt30** | Char_t| number of cleaned jets above 30 GeV |

### <a id='ncleanedjetspt30btagged'></a>nCleanedJetsPt30BTagged [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **nCleanedJetsPt30BTagged** | Char_t| number of cleaned jets above 30 GeV passing the b-tagging requirement |
| **nCleanedJetsPt30BTagged_bTagSF** | Char_t| number of cleaned jets above 30 GeV passing the b-tagging requirement with SF applied |

### <a id='overalleventweight'></a>overallEventWeight [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **overallEventWeight** | Float_t| Event weight: Generator_weight*XS*puWeight*(relevant k-factors where applicable). Must be normalized by sum of genEventSumw in the Runs tree |

### <a id='passedfiducial'></a>passedFiducial [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **passedFiducial** | Char_t| event passes fiducial selection at gen level |

### <a id='puweight'></a>puWeight [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **puWeight** | Float_t| puWeight/F |

### <a id='puweightdn'></a>puWeightDn [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **puWeightDn** | Float_t| puWeightDn/F |

### <a id='puweightup'></a>puWeightUp [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **puWeightUp** | Float_t| puWeightUp/F |

### <a id='run'></a>run [<sup>[back to top]</sup>](#events-tree-content)
| Object property | Type | Description |
| - | - | - |
| **run** | UInt_t| run/i |

## AllEvents tree content

| Collection | Description |
| - | - |
| [**FidDressedLeps**](#fiddressedleps) | gen dressed leps for fiducial analysis |
| [**FidZ**](#fidz) | Zs made of FidDressedLeps |
| [**FidZ1**](#fidz1) | FidZ1_mass/F |
| [**FidZ2**](#fidz2) | FidZ2_mass/F |
| [**FidZZ**](#fidzz) | Index of 1st Z1 daughter in FidDressedLeps collection |
| [**GenDressedLepton**](#gendressedlepton) | Dressed leptons from Rivet-based ParticleLevelProducer |
| [**GenJet**](#genjet) | slimmedGenJets, i.e. ak4 Jets made with visible genparticles |
| [**GenJetAK8**](#genjetak8) | slimmedGenJetsAK8, i.e. ak8 Jets made with visible genparticles |
| [**GenZZ**](#genzz) | product of pdgId of the four gen leptons from ZZ decay |
| [**Generator**](#generator) | MC generator weight |
| [**HTXS**](#htxs) | number of jets with pt>25 GeV as identified in HTXS |
| [**LHEPdfWeight**](#lhepdfweight) | LHE pdf variation weights (w_var / w_nominal) for LHA IDs 325300 - 325402 |
| [**LHEReweightingWeight**](#lhereweightingweight) |  |
| [**LHEScaleWeight**](#lhescaleweight) | LHE scale variation weights (w_var / w_nominal); [0] is renscfact=0.5d0 facscfact=0.5d0 ; [1] is renscfact=0.5d0 facscfact=1d0 ; [2] is renscfact=0.5d0 facscfact=2d0 ; [3] is renscfact=1d0 facscfact=0.5d0 ; [4] is renscfact=1d0 facscfact=1d0 ; [5] is renscfact=1d0 facscfact=2d0 ; [6] is renscfact=2d0 facscfact=0.5d0 ; [7] is renscfact=2d0 facscfact=1d0 ; [8] is renscfact=2d0 facscfact=2d0  |
| [**Pileup**](#pileup) | the true mean number of the poisson distribution for this event from which the number of interactions each bunch crossing has been sampled |
| [**event**](#event) | event/l |
| [**ggH**](#ggh) | Reweighting for ggH as a function of njets and pT |
| [**luminosityBlock**](#luminosityblock) | luminosityBlock/i |
| [**overallEventWeight**](#overalleventweight) | Event weight: Generator_weight*XS*puWeight*(relevant k-factors where applicable). Must be normalized by sum of genEventSumw in the Runs tree |
| [**passedFiducial**](#passedfiducial) | event passes fiducial selection at gen level |
| [**puWeight**](#puweight) | puWeight/F |
| [**puWeightDn**](#puweightdn) | puWeightDn/F |
| [**puWeightUp**](#puweightup) | puWeightUp/F |
| [**run**](#run) | run/i |

## AllEvents tree detail

### <a id='fiddressedleps'></a>FidDressedLeps [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidDressedLeps_RelIso** | Float_t| FidDressedLeps_RelIso[nFidDressedLeps]/F |
| **FidDressedLeps_eta** | Float_t| FidDressedLeps_eta[nFidDressedLeps]/F |
| **FidDressedLeps_id** | Float_t| FidDressedLeps_id[nFidDressedLeps]/F |
| **FidDressedLeps_mass** | Float_t| FidDressedLeps_mass[nFidDressedLeps]/F |
| **FidDressedLeps_momid** | Float_t| FidDressedLeps_momid[nFidDressedLeps]/F |
| **FidDressedLeps_mommomid** | Float_t| FidDressedLeps_mommomid[nFidDressedLeps]/F |
| **FidDressedLeps_phi** | Float_t| FidDressedLeps_phi[nFidDressedLeps]/F |
| **FidDressedLeps_pt** | Float_t| FidDressedLeps_pt[nFidDressedLeps]/F |
| **nFidDressedLeps** | Int_t| gen dressed leps for fiducial analysis |

### <a id='fidz'></a>FidZ [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidZ_DauPdgId** | Int_t| FidZ decay flavour |
| **FidZ_MomPdgId** | Int_t| FidZ mother Id |
| **nFidZ** | Int_t| Zs made of FidDressedLeps |

### <a id='fidz1'></a>FidZ1 [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidZ1_mass** | Float_t| FidZ1_mass/F |

### <a id='fidz2'></a>FidZ2 [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidZ2_mass** | Float_t| FidZ2_mass/F |

### <a id='fidzz'></a>FidZZ [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **FidZZ_GenJetLeadingIdx** | Short_t(index to Genjetleading)| FidZZ_GenJetLeadingIdx/S |
| **FidZZ_GenJetSubleadingIdx** | Short_t(index to Genjetsubleading)| FidZZ_GenJetSubleadingIdx/S |
| **FidZZ_Phi** | Float_t| FidZZ_Phi/F |
| **FidZZ_Phi1** | Float_t| FidZZ_Phi1/F |
| **FidZZ_Z1l1Idx** | Short_t(index to Z1L1)| Index of 1st Z1 daughter in FidDressedLeps collection |
| **FidZZ_Z1l2Idx** | Short_t(index to Z1L2)| Index of 2nd Z1 daughter in FidDressedLeps collection |
| **FidZZ_Z2l1Idx** | Short_t(index to Z2L1)| Index of 1st Z2 daughter in FidDressedLeps collection |
| **FidZZ_Z2l2Idx** | Short_t(index to Z2L2)| Index of 2nd Z1 daughter in FidDressedLeps collection |
| **FidZZ_costheta1** | Float_t| FidZZ_costheta1/F |
| **FidZZ_costheta2** | Float_t| FidZZ_costheta2/F |
| **FidZZ_costhetastar** | Float_t| FidZZ_costhetastar/F |
| **FidZZ_eta** | Float_t| FidZZ_eta/F |
| **FidZZ_mass** | Float_t| mass of gen ZZ made with FidDressedLeps |
| **FidZZ_nCleanedGenJetsPt30** | Char_t| FidZZ_nCleanedGenJetsPt30/B |
| **FidZZ_phi** | Float_t| FidZZ_phi/F |
| **FidZZ_pt** | Float_t| FidZZ_pt/F |
| **FidZZ_rapidity** | Float_t| FidZZ_rapidity/F |

### <a id='gendressedlepton'></a>GenDressedLepton [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **GenDressedLepton_eta** | Float_t| eta |
| **GenDressedLepton_hasTauAnc** | Bool_t| true if Dressed lepton has a tau as ancestor |
| **GenDressedLepton_mass** | Float_t| mass |
| **GenDressedLepton_pdgId** | Int_t| PDG id |
| **GenDressedLepton_phi** | Float_t| phi |
| **GenDressedLepton_pt** | Float_t| pt |
| **nGenDressedLepton** | Int_t| Dressed leptons from Rivet-based ParticleLevelProducer |

### <a id='genjet'></a>GenJet [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **GenJet_eta** | Float_t| eta |
| **GenJet_hadronFlavour** | UChar_t| flavour from hadron ghost clustering |
| **GenJet_mass** | Float_t| mass |
| **GenJet_partonFlavour** | Short_t| flavour from parton matching |
| **GenJet_phi** | Float_t| phi |
| **GenJet_pt** | Float_t| pt |
| **nGenJet** | Int_t| slimmedGenJets, i.e. ak4 Jets made with visible genparticles |

### <a id='genjetak8'></a>GenJetAK8 [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **GenJetAK8_eta** | Float_t| eta |
| **GenJetAK8_hadronFlavour** | UChar_t| flavour from hadron ghost clustering |
| **GenJetAK8_mass** | Float_t| mass |
| **GenJetAK8_partonFlavour** | Short_t| flavour from parton matching |
| **GenJetAK8_phi** | Float_t| phi |
| **GenJetAK8_pt** | Float_t| pt |
| **nGenJetAK8** | Int_t| slimmedGenJetsAK8, i.e. ak8 Jets made with visible genparticles |

### <a id='genzz'></a>GenZZ [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **GenZZ_FinalState** | Int_t| product of pdgId of the four gen leptons from ZZ decay |

### <a id='generator'></a>Generator [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **Generator_weight** | Float_t| MC generator weight |

### <a id='htxs'></a>HTXS [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **HTXS_Higgs_pt** | Float_t| pt of the Higgs boson as identified in HTXS |
| **HTXS_Higgs_y** | Float_t| rapidity of the Higgs boson as identified in HTXS |
| **HTXS_njets25** | UChar_t| number of jets with pt>25 GeV as identified in HTXS |
| **HTXS_njets30** | UChar_t| number of jets with pt>30 GeV as identified in HTXS |
| **HTXS_stage1_1_cat_pTjet25GeV** | Int_t| HTXS stage-1.1 category(jet pt>25 GeV) |
| **HTXS_stage1_1_cat_pTjet30GeV** | Int_t| HTXS stage-1.1 category(jet pt>30 GeV) |
| **HTXS_stage1_1_fine_cat_pTjet25GeV** | Int_t| HTXS stage-1.1-fine category(jet pt>25 GeV) |
| **HTXS_stage1_1_fine_cat_pTjet30GeV** | Int_t| HTXS stage-1.1-fine category(jet pt>30 GeV) |
| **HTXS_stage1_2_cat_pTjet25GeV** | Int_t| HTXS stage-1.2 category(jet pt>25 GeV) |
| **HTXS_stage1_2_cat_pTjet30GeV** | Int_t| HTXS stage-1.2 category(jet pt>30 GeV) |
| **HTXS_stage1_2_fine_cat_pTjet25GeV** | Int_t| HTXS stage-1.2-fine category(jet pt>25 GeV) |
| **HTXS_stage1_2_fine_cat_pTjet30GeV** | Int_t| HTXS stage-1.2-fine category(jet pt>30 GeV) |
| **HTXS_stage_0** | Int_t| HTXS stage-0 category |
| **HTXS_stage_1_pTjet25** | Int_t| HTXS stage-1 category (jet pt>25 GeV) |
| **HTXS_stage_1_pTjet30** | Int_t| HTXS stage-1 category (jet pt>30 GeV) |

### <a id='lhepdfweight'></a>LHEPdfWeight [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEPdfWeight** | Float_t| LHE pdf variation weights (w_var / w_nominal) for LHA IDs 325300 - 325402 |
| **nLHEPdfWeight** | Int_t|  |

### <a id='lhereweightingweight'></a>LHEReweightingWeight [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEReweightingWeight** | Float_t|  |
| **nLHEReweightingWeight** | Int_t|  |

### <a id='lhescaleweight'></a>LHEScaleWeight [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEScaleWeight** | Float_t| LHE scale variation weights (w_var / w_nominal); [0] is renscfact=0.5d0 facscfact=0.5d0 ; [1] is renscfact=0.5d0 facscfact=1d0 ; [2] is renscfact=0.5d0 facscfact=2d0 ; [3] is renscfact=1d0 facscfact=0.5d0 ; [4] is renscfact=1d0 facscfact=1d0 ; [5] is renscfact=1d0 facscfact=2d0 ; [6] is renscfact=2d0 facscfact=0.5d0 ; [7] is renscfact=2d0 facscfact=1d0 ; [8] is renscfact=2d0 facscfact=2d0  |
| **nLHEScaleWeight** | Int_t|  |

### <a id='pileup'></a>Pileup [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **Pileup_nTrueInt** | Float_t| the true mean number of the poisson distribution for this event from which the number of interactions each bunch crossing has been sampled |

### <a id='event'></a>event [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **event** | ULong64_t| event/l |

### <a id='ggh'></a>ggH [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **ggH_NNLOPS_Weight** | Float_t| Reweighting for ggH as a function of njets and pT |

### <a id='luminosityblock'></a>luminosityBlock [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **luminosityBlock** | UInt_t| luminosityBlock/i |

### <a id='overalleventweight'></a>overallEventWeight [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **overallEventWeight** | Float_t| Event weight: Generator_weight*XS*puWeight*(relevant k-factors where applicable). Must be normalized by sum of genEventSumw in the Runs tree |

### <a id='passedfiducial'></a>passedFiducial [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **passedFiducial** | Char_t| event passes fiducial selection at gen level |

### <a id='puweight'></a>puWeight [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **puWeight** | Float_t| puWeight/F |

### <a id='puweightdn'></a>puWeightDn [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **puWeightDn** | Float_t| puWeightDn/F |

### <a id='puweightup'></a>puWeightUp [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **puWeightUp** | Float_t| puWeightUp/F |

### <a id='run'></a>run [<sup>[back to top]</sup>](#allevents-tree-content)
| Object property | Type | Description |
| - | - | - |
| **run** | UInt_t| run/i |

## Runs tree content

| Collection | Description |
| - | - |
| [**LHEPdfSumw**](#lhepdfsumw) | Sum of genEventWeight * LHEPdfWeight[i], divided by genEventSumw |
| [**LHEScaleSumw**](#lhescalesumw) | Sum of genEventWeight * LHEScaleWeight[i], divided by genEventSumw |
| [**PSSumw**](#pssumw) | Sum of genEventWeight * PSWeight[i], divided by genEventSumw |
| [**genEventCount**](#geneventcount) | event count |
| [**genEventSumw**](#geneventsumw) | sum of gen weights |
| [**genEventSumw2**](#geneventsumw2) | sum of gen (weight^2) |
| [**run**](#run) | run/i |

## Runs tree detail

### <a id='lhepdfsumw'></a>LHEPdfSumw [<sup>[back to top]</sup>](#runs-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEPdfSumw** | Double_t| Sum of genEventWeight * LHEPdfWeight[i], divided by genEventSumw |
| **nLHEPdfSumw** | Int_t| Number of entries in LHEPdfSumw |

### <a id='lhescalesumw'></a>LHEScaleSumw [<sup>[back to top]</sup>](#runs-tree-content)
| Object property | Type | Description |
| - | - | - |
| **LHEScaleSumw** | Double_t| Sum of genEventWeight * LHEScaleWeight[i], divided by genEventSumw |
| **nLHEScaleSumw** | Int_t| Number of entries in LHEScaleSumw |

### <a id='pssumw'></a>PSSumw [<sup>[back to top]</sup>](#runs-tree-content)
| Object property | Type | Description |
| - | - | - |
| **PSSumw** | Double_t| Sum of genEventWeight * PSWeight[i], divided by genEventSumw |
| **nPSSumw** | Int_t| Number of entries in PSSumw |

### <a id='geneventcount'></a>genEventCount [<sup>[back to top]</sup>](#runs-tree-content)
| Object property | Type | Description |
| - | - | - |
| **genEventCount** | Long64_t| event count |

### <a id='geneventsumw'></a>genEventSumw [<sup>[back to top]</sup>](#runs-tree-content)
| Object property | Type | Description |
| - | - | - |
| **genEventSumw** | Double_t| sum of gen weights |

### <a id='geneventsumw2'></a>genEventSumw2 [<sup>[back to top]</sup>](#runs-tree-content)
| Object property | Type | Description |
| - | - | - |
| **genEventSumw2** | Double_t| sum of gen (weight^2) |

### <a id='run'></a>run [<sup>[back to top]</sup>](#runs-tree-content)
| Object property | Type | Description |
| - | - | - |
| **run** | UInt_t| run/i |

## LuminosityBlocks tree content

| Collection | Description |
| - | - |
| [**GenFilter**](#genfilter) | generator filter: efficiency |
| [**luminosityBlock**](#luminosityblock) | luminosityBlock/i |
| [**run**](#run) | run/i |

## LuminosityBlocks tree detail

### <a id='genfilter'></a>GenFilter [<sup>[back to top]</sup>](#luminosityblocks-tree-content)
| Object property | Type | Description |
| - | - | - |
| **GenFilter_filterEfficiency** | Float_t| generator filter: efficiency |
| **GenFilter_filterEfficiencyError** | Float_t| generator filter: efficiency error |
| **GenFilter_numEventsPassed** | Int_t| generator filter: passed number of events |
| **GenFilter_numEventsTotal** | Int_t| generator filter: total number of events |

### <a id='luminosityblock'></a>luminosityBlock [<sup>[back to top]</sup>](#luminosityblocks-tree-content)
| Object property | Type | Description |
| - | - | - |
| **luminosityBlock** | UInt_t| luminosityBlock/i |

### <a id='run'></a>run [<sup>[back to top]</sup>](#luminosityblocks-tree-content)
| Object property | Type | Description |
| - | - | - |
| **run** | UInt_t| run/i |

