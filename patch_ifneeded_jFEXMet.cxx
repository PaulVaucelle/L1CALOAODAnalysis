--- a/Root/jFEXMet.cxx
+++ b/Root/jFEXMet.cxx
@@ -168,6 +168,22 @@
   MetTree->Branch("ActualMu", &m_actual_mu);
   MetTree->Branch("PassZB", &m_passZB);
   MetTree->Branch("jFEX_MET", &m_jfexMET);
+  // extra branches
+  MetTree->Branch("jTower_module", &m_jTowerModule);
+  MetTree->Branch("jTower_fpga", &m_jTowerFpga);
+  MetTree->Branch("jTower_globalEta", &m_jTowerGlobalEta);
+  MetTree->Branch("jTower_globalPhi", &m_jTowerGlobalPhi);
+  MetTree->Branch("jTower_isSat", &m_jTowerSat);
+  MetTree->Branch("jFEX_MET_Ex", &m_jfexMetEx);
+  MetTree->Branch("jFEX_MET_Ey", &m_jfexMetEy);
+  MetTree->Branch("RunNumber", &m_runNumber);
+  MetTree->Branch("EventNumber", &m_eventNumberFull);
+  MetTree->Branch("LumiBlock", &m_lumiBlock);
+  MetTree->Branch("BCID", &m_bcid);
+  MetTree->Branch("DiMuonPt", &m_zPt);
+  MetTree->Branch("DiMuonEta", &m_zEta);
+  MetTree->Branch("DiMuonPhi", &m_zPhi);
+  MetTree->Branch("DiMuonMass", &m_zMass);
 
   ANA_MSG_INFO("Initialize done");
   return StatusCode::SUCCESS;
@@ -192,6 +208,8 @@
   m_eventNumber = eventInfo->eventNumber();
   m_runNumber = eventInfo->runNumber();
   m_bcid = eventInfo->bcid();
+  m_lumiBlock = eventInfo->lumiBlock();
+  m_eventNumberFull = eventInfo->eventNumber();
   m_eventCounter += 1;
   int LB = eventInfo->lumiBlock();
   int mu = eventInfo->averageInteractionsPerCrossing(); 
@@ -223,6 +241,8 @@
 */
 
   LVL1::MetTob jFexRoIDataMet = LVL1::MetTob::sumFromMETTobs(m_jFEXMetTobs);
+  // Z candidate for the tree (the original selection below is left untouched)
+  ANA_CHECK(this->findZCandidate());
   for (const auto* jTower: *m_jFexTowersEmulated) {
     m_jTowerEt.push_back(jTower->jTowerEt());
     m_jTowerEta.push_back(jTower->eta());
@@ -230,6 +250,11 @@
     m_jTowerCaloSource.push_back(jTower->Calosource());
     m_jTowerIsCore.push_back(jTower->isCore());
     m_jTowerSimID.push_back(jTower->jFEXtowerID());
+    m_jTowerModule.push_back(jTower->module());
+    m_jTowerFpga.push_back(jTower->fpga());
+    m_jTowerSat.push_back(jTower->isjTowerSat().empty() ? false : jTower->isjTowerSat().at(0));
 
     int jTowerEt = jTower->jTowerEt();
     int jTowerEtMeV;
@@ -249,6 +274,8 @@
   m_actual_mu.push_back(actual_mu);
   m_passZB.push_back(passZB);
   m_jfexMET.push_back(jFexRoIDataMet.EtGeV());
+  m_jfexMetEx.push_back(jFexRoIDataMet.Ex);
+  m_jfexMetEy.push_back(jFexRoIDataMet.Ey);
   if (m_writeTree == 1) {
     tree("MetTree")->Fill();
   }
@@ -400,6 +427,37 @@
     ANA_CHECK (evtStore()->retrieve (m_jFexTowersEmulated, "L1_jFexEmulatedTowers"));
   }
 
+  // Offline muons (needed for the Z candidate and for doRates = 0).
+  // Skip this block if your version already retrieves "Muons".
+  m_offlineMuons = nullptr;
+  if (evtStore()->contains<xAOD::MuonContainer>("Muons")) {
+    ANA_CHECK (evtStore()->retrieve (m_offlineMuons, "Muons"));
+  }
+
+  return StatusCode::SUCCESS;
+}
+
+StatusCode jFEXMet::findZCandidate() {
+  m_zPt = -1.;
+  m_zEta = -999.;
+  m_zPhi = -999.;
+  m_zMass = -1.;
+  if (!m_offlineMuons) return StatusCode::SUCCESS;
+
+  // same cuts as the selection in execute(): exactly two good muons,
+  // opposite charge, dimuon mass within 25 GeV of the Z mass
+  auto goodMuons = std::make_unique<ConstDataVector<xAOD::MuonContainer>>(SG::VIEW_ELEMENTS);
+  ANA_CHECK(this->getGoodMuons(m_offlineMuons, goodMuons));
+  if (m_offlineMuons->size() != 2 || goodMuons->size() != 2) return StatusCode::SUCCESS;
+  if (goodMuons->at(0)->charge() * goodMuons->at(1)->charge() > 0) return StatusCode::SUCCESS;
+
+  const auto zMomentum = goodMuons->at(0)->genvecP4() + goodMuons->at(1)->genvecP4();
+  if (std::abs(zMomentum.M() - 91187.6) >= 25000.) return StatusCode::SUCCESS;
+
+  m_zPt = zMomentum.pt();
+  m_zEta = zMomentum.eta();
+  m_zPhi = zMomentum.phi();
+  m_zMass = zMomentum.M();
   return StatusCode::SUCCESS;
 }
 
@@ -448,6 +506,14 @@
   
   m_jfexMET.clear();
 
+  m_jTowerModule.clear();
+  m_jTowerFpga.clear();
+  m_jTowerSat.clear();

+
   return StatusCode::SUCCESS;
 }
 
--- a/L1CaloAODAnalysis/jFEXMet.h
+++ b/L1CaloAODAnalysis/jFEXMet.h
@@ -30,6 +30,8 @@
  private:
     StatusCode retrieveContainers();
     StatusCode clearVectors();
+    // Z candidate (same selection as in execute), computed before the tree Fill
+    StatusCode findZCandidate();
 
     std::string getIdstring (const xAOD::jFexTower* jfexTowerRoI );
 
@@ -86,6 +88,24 @@
     std::vector<bool> m_passZB;
     std::vector<float> m_jfexMET;
 
+    // extra tower information (one entry per tower, same order as jTower_*)
+    std::vector<int> m_jTowerModule;
+    std::vector<int> m_jTowerFpga;
+    std::vector<bool> m_jTowerSat;
+    // jFEX MET components in MeV (one entry per event)
+    // event scalars
+    unsigned int m_lumiBlock = 0;
+    unsigned long long m_eventNumberFull = 0;
+    // Z candidate in MeV and radians, -1 / -999 if no Z in the event
+    double m_zPt = -1.;
+    double m_zEta = -999.;
+    double m_zPhi = -999.;
+    double m_zMass = -1.;
+
     std::vector<float> m_eTowerEt;
     std::vector<float> m_eTowerEtMeV;
     std::vector<float> m_eTowerPhi;
