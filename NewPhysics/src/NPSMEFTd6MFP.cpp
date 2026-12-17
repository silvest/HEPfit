/* 
 * Copyright (C) 2012 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 * 
 * Created on 18 September 2023, 16:23
 * 
 */


#include "NPSMEFTd6MFP.h"
#include <unordered_map>



std::string NPSMEFTd6MFP::NPSMEFTd6MFPVars[NNPSMEFTd6MFPVars] = {
    "CG_LNP", "CW_LNP", "CHG_LNP", "CHW_LNP", "CHB_LNP", "CHWB_LNP", "CHD_LNP", "CHbox_LNP", "CH_LNP",
    "CHl1_11r_LNP", "CHl1_22r_LNP", "CHl1_33r_LNP", "CHl3_11r_LNP", "CHl3_22r_LNP", "CHl3_33r_LNP", 
    "CHe_11r_LNP", "CHe_22r_LNP", "CHe_33r_LNP",
    "CHq1_aar_LNP", "CHq1_33r_LNP", "CHq3_aar_LNP", "CHq3_33r_LNP", 
    "CHu_11r_LNP", "CHu_22r_LNP", "CHu_33r_LNP", "CHd_11r_LNP", "CHd_22r_LNP", "CHd_33r_LNP", "CHud_11r_LNP", 
    "CuH_33r_LNP",
    "CuG_33r_LNP", "CuW_33r_LNP", "CuB_33r_LNP", 
    "Cll_1111r_LNP", "Cll_2222r_LNP", "Cll_3333r_LNP", "Cll_1122r_LNP", "Cll_1133r_LNP", "Cll_2233r_LNP", 
    "Cll_1221r_LNP", "Cll_1331r_LNP", "Cll_2332r_LNP", "Cll_1213r_LNP",
    "Clq1_11aar_LNP", "Clq1_22aar_LNP", "Clq1_33aar_LNP", "Clq1_1133r_LNP", "Clq1_2233r_LNP", "Clq1_3333r_LNP",
    "Clq3_11aar_LNP", "Clq3_22aar_LNP", "Clq3_33aar_LNP", "Clq3_1133r_LNP", "Clq3_2233r_LNP", "Clq3_3333r_LNP",
    "Cee_1111r_LNP", "Cee_2222r_LNP", "Cee_3333r_LNP", "Cee_1122r_LNP", "Cee_1133r_LNP", "Cee_2233r_LNP",
    "Ceu_1111r_LNP", "Ceu_2222r_LNP", "Ceu_3333r_LNP", "Ceu_1122r_LNP", "Ceu_1133r_LNP", "Ceu_2233r_LNP", 
    "Ceu_2211r_LNP", "Ceu_3311r_LNP", "Ceu_3322r_LNP", "Ceu_1332r_LNP",
    "Ced_1111r_LNP", "Ced_2222r_LNP", "Ced_3333r_LNP", "Ced_1122r_LNP", "Ced_1133r_LNP", "Ced_2233r_LNP", 
    "Ced_2211r_LNP", "Ced_3311r_LNP", "Ced_3322r_LNP", 
    "Cle_1111r_LNP", "Cle_2222r_LNP", "Cle_3333r_LNP", "Cle_1122r_LNP", "Cle_1133r_LNP", "Cle_2233r_LNP", 
    "Cle_2211r_LNP", "Cle_3311r_LNP", "Cle_3322r_LNP", 
    "Clu_1111r_LNP", "Clu_2222r_LNP", "Clu_3333r_LNP", "Clu_1122r_LNP", "Clu_1133r_LNP", "Clu_2233r_LNP", 
    "Clu_2211r_LNP", "Clu_3311r_LNP", "Clu_3322r_LNP", 
    "Cld_1111r_LNP", "Cld_2222r_LNP", "Cld_3333r_LNP", "Cld_1122r_LNP", "Cld_1133r_LNP", "Cld_2233r_LNP", 
    "Cld_2211r_LNP", "Cld_3311r_LNP", "Cld_3322r_LNP", "Cld_2332r_LNP",
    "Cqe_aa11r_LNP", "Cqe_aa22r_LNP", "Cqe_aa33r_LNP", "Cqe_3311r_LNP", "Cqe_3322r_LNP", "Cqe_3333r_LNP",
    "Cledq_3333r_LNP",
    "Cqq1_aabbr_LNP", "Cqq1_abbar_LNP", "Cqq1_a33ar_LNP","Cqq1_aa33r_LNP", "Cqq1_3333r_LNP",
    "Cqq3_aabbr_LNP", "Cqq3_abbar_LNP", "Cqq3_a33ar_LNP","Cqq3_aa33r_LNP", "Cqq3_3333r_LNP",
    "Cuu_1111r_LNP", "Cuu_2222r_LNP", "Cuu_3333r_LNP", "Cuu_1122r_LNP", "Cuu_1133r_LNP", "Cuu_2233r_LNP", "Cuu_1221r_LNP", "Cuu_1331r_LNP", "Cuu_2332r_LNP",
    "Cdd_1111r_LNP", "Cdd_2222r_LNP", "Cdd_3333r_LNP", "Cdd_1122r_LNP", "Cdd_1133r_LNP", "Cdd_2233r_LNP", "Cdd_1221r_LNP", "Cdd_1331r_LNP", "Cdd_2332r_LNP",
    "Cud1_1111r_LNP", "Cud1_2222r_LNP", "Cud1_3333r_LNP", "Cud1_1122r_LNP", "Cud1_2211r_LNP", "Cud1_1133r_LNP", "Cud1_3311r_LNP", "Cud1_2233r_LNP", "Cud1_3322r_LNP",
    "Cud8_1111r_LNP", "Cud8_2222r_LNP", "Cud8_3333r_LNP", "Cud8_1122r_LNP", "Cud8_2211r_LNP", "Cud8_1133r_LNP", "Cud8_3311r_LNP", "Cud8_2233r_LNP", "Cud8_3322r_LNP",
    "Cqu1_aa11r_LNP", "Cqu1_aa22r_LNP", "Cqu1_aa33r_LNP", "Cqu1_3311r_LNP", "Cqu1_3322r_LNP", "Cqu1_3333r_LNP",
    "Cqu8_aa11r_LNP", "Cqu8_aa22r_LNP", "Cqu8_aa33r_LNP", "Cqu8_3311r_LNP", "Cqu8_3322r_LNP", "Cqu8_3333r_LNP",
    "Cqd1_aa11r_LNP", "Cqd1_aa22r_LNP", "Cqd1_aa33r_LNP", "Cqd1_3311r_LNP", "Cqd1_3322r_LNP", "Cqd1_3333r_LNP",
    "Cqd8_aa11r_LNP", "Cqd8_aa22r_LNP", "Cqd8_aa33r_LNP", "Cqd8_3311r_LNP", "Cqd8_3322r_LNP", "Cqd8_3333r_LNP",
    "Lambda_NP"
};

NPSMEFTd6MFP::NPSMEFTd6MFP()
: NPSMEFTd6General() {
    setModelName("NPSMEFTd6MFP");
    restrictWilsonCoefficientInputs(NPSMEFTd6MFPVars);
    SMEFTBasisFlag = "MFP";
    ModelParamMap.insert(std::make_pair("CG_LNP", std::cref(CG_LNP)));
    ModelParamMap.insert(std::make_pair("CW_LNP", std::cref(CW_LNP)));
    ModelParamMap.insert(std::make_pair("CHG_LNP", std::cref(CHG_LNP)));
    ModelParamMap.insert(std::make_pair("CHW_LNP", std::cref(CHW_LNP)));
    ModelParamMap.insert(std::make_pair("CHB_LNP", std::cref(CHB_LNP)));
    ModelParamMap.insert(std::make_pair("CHWB_LNP", std::cref(CHWB_LNP)));
    ModelParamMap.insert(std::make_pair("CHD_LNP", std::cref(CHD_LNP)));
    ModelParamMap.insert(std::make_pair("CHbox_LNP", std::cref(CHbox_LNP)));
    ModelParamMap.insert(std::make_pair("CH_LNP", std::cref(CH_LNP)));
    ModelParamMap.insert(std::make_pair("CHl1_11r_LNP", std::cref(CHl1_11r_LNP)));
    ModelParamMap.insert(std::make_pair("CHl1_22r_LNP", std::cref(CHl1_22r_LNP)));
    ModelParamMap.insert(std::make_pair("CHl1_33r_LNP", std::cref(CHl1_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CHl3_11r_LNP", std::cref(CHl3_11r_LNP)));
    ModelParamMap.insert(std::make_pair("CHl3_22r_LNP", std::cref(CHl3_22r_LNP)));
    ModelParamMap.insert(std::make_pair("CHl3_33r_LNP", std::cref(CHl3_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CHe_11r_LNP", std::cref(CHe_11r_LNP)));
    ModelParamMap.insert(std::make_pair("CHe_22r_LNP", std::cref(CHe_22r_LNP)));
    ModelParamMap.insert(std::make_pair("CHe_33r_LNP", std::cref(CHe_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CHq1_aar_LNP", std::cref(CHq1_aar_LNP)));
    ModelParamMap.insert(std::make_pair("CHq1_33r_LNP", std::cref(CHq1_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CHq3_aar_LNP", std::cref(CHq3_aar_LNP)));
    ModelParamMap.insert(std::make_pair("CHq3_33r_LNP", std::cref(CHq3_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CHu_11r_LNP", std::cref(CHu_11r_LNP)));
    ModelParamMap.insert(std::make_pair("CHu_22r_LNP", std::cref(CHu_22r_LNP)));
    ModelParamMap.insert(std::make_pair("CHu_33r_LNP", std::cref(CHu_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CHd_11r_LNP", std::cref(CHd_11r_LNP)));
    ModelParamMap.insert(std::make_pair("CHd_22r_LNP", std::cref(CHd_22r_LNP)));
    ModelParamMap.insert(std::make_pair("CHd_33r_LNP", std::cref(CHd_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CHud_11r_LNP", std::cref(CHud_11r_LNP)));
    ModelParamMap.insert(std::make_pair("CuH_33r_LNP", std::cref(CuH_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CuG_33r_LNP", std::cref(CuG_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CuW_33r_LNP", std::cref(CuW_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CuB_33r_LNP", std::cref(CuB_33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1111r_LNP", std::cref(Cll_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_2222r_LNP", std::cref(Cll_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_3333r_LNP", std::cref(Cll_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1122r_LNP", std::cref(Cll_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1133r_LNP", std::cref(Cll_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_2233r_LNP", std::cref(Cll_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1221r_LNP", std::cref(Cll_1221r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1331r_LNP", std::cref(Cll_1331r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_2332r_LNP", std::cref(Cll_2332r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1213r_LNP", std::cref(Cll_1213r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_11aar_LNP", std::cref(Clq1_11aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_22aar_LNP", std::cref(Clq1_22aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_33aar_LNP", std::cref(Clq1_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_1133r_LNP", std::cref(Clq1_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_2233r_LNP", std::cref(Clq1_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_3333r_LNP", std::cref(Clq1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_11aar_LNP", std::cref(Clq3_11aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_22aar_LNP", std::cref(Clq3_22aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_33aar_LNP", std::cref(Clq3_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_1133r_LNP", std::cref(Clq3_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_2233r_LNP", std::cref(Clq3_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_3333r_LNP", std::cref(Clq3_3333r_LNP))); 
    ModelParamMap.insert(std::make_pair("Cee_1111r_LNP", std::cref(Cee_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_2222r_LNP", std::cref(Cee_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_3333r_LNP", std::cref(Cee_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_1122r_LNP", std::cref(Cee_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_1133r_LNP", std::cref(Cee_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_2233r_LNP", std::cref(Cee_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_1111r_LNP", std::cref(Ceu_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_1122r_LNP", std::cref(Ceu_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_1133r_LNP", std::cref(Ceu_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_2222r_LNP", std::cref(Ceu_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_2233r_LNP", std::cref(Ceu_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_3333r_LNP", std::cref(Ceu_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_2211r_LNP", std::cref(Ceu_2211r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_3311r_LNP", std::cref(Ceu_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_3322r_LNP", std::cref(Ceu_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_1332r_LNP", std::cref(Ceu_1332r_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_1111r_LNP", std::cref(Ced_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_1122r_LNP", std::cref(Ced_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_1133r_LNP", std::cref(Ced_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_2222r_LNP", std::cref(Ced_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_2233r_LNP", std::cref(Ced_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_3333r_LNP", std::cref(Ced_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_1111r_LNP", std::cref(Cle_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_1122r_LNP", std::cref(Cle_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_1133r_LNP", std::cref(Cle_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_2222r_LNP", std::cref(Cle_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_2233r_LNP", std::cref(Cle_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_3333r_LNP", std::cref(Cle_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_2211r_LNP", std::cref(Cle_2211r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_3311r_LNP", std::cref(Cle_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_3322r_LNP", std::cref(Cle_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_1111r_LNP", std::cref(Clu_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_1122r_LNP", std::cref(Clu_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_1133r_LNP", std::cref(Clu_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_2222r_LNP", std::cref(Clu_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_2233r_LNP", std::cref(Clu_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_3333r_LNP", std::cref(Clu_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_2211r_LNP", std::cref(Clu_2211r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_3311r_LNP", std::cref(Clu_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_3322r_LNP", std::cref(Clu_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_1111r_LNP", std::cref(Cld_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_1122r_LNP", std::cref(Cld_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_1133r_LNP", std::cref(Cld_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_2222r_LNP", std::cref(Cld_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_2233r_LNP", std::cref(Cld_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_3333r_LNP", std::cref(Cld_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_2211r_LNP", std::cref(Cld_2211r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_3311r_LNP", std::cref(Cld_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_3322r_LNP", std::cref(Cld_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_2332r_LNP", std::cref(Cld_2332r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_aa11r_LNP", std::cref(Cqe_aa11r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_aa22r_LNP", std::cref(Cqe_aa22r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_aa33r_LNP", std::cref(Cqe_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_3311r_LNP", std::cref(Cqe_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_3322r_LNP", std::cref(Cqe_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_3333r_LNP", std::cref(Cqe_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cledq_3333r_LNP", std::cref(Cledq_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq1_aabbr_LNP", std::cref(Cqq1_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq1_abbar_LNP", std::cref(Cqq1_abbar_LNP)));  
    ModelParamMap.insert(std::make_pair("Cqq1_a33ar_LNP", std::cref(Cqq1_a33ar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq1_aa33r_LNP", std::cref(Cqq1_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq1_3333r_LNP", std::cref(Cqq1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_aabbr_LNP", std::cref(Cqq3_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_abbar_LNP", std::cref(Cqq3_abbar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_a33ar_LNP", std::cref(Cqq3_a33ar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_aa33r_LNP", std::cref(Cqq3_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_3333r_LNP", std::cref(Cqq3_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_1111r_LNP", std::cref(Cuu_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_2222r_LNP", std::cref(Cuu_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_3333r_LNP", std::cref(Cuu_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_1122r_LNP", std::cref(Cuu_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_1133r_LNP", std::cref(Cuu_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_2233r_LNP", std::cref(Cuu_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_1221r_LNP", std::cref(Cuu_1221r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_1331r_LNP", std::cref(Cuu_1331r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_2332r_LNP", std::cref(Cuu_2332r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_1111r_LNP", std::cref(Cdd_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_2222r_LNP", std::cref(Cdd_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_3333r_LNP", std::cref(Cdd_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_1122r_LNP", std::cref(Cdd_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_1133r_LNP", std::cref(Cdd_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_2233r_LNP", std::cref(Cdd_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_1221r_LNP", std::cref(Cdd_1221r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_1331r_LNP", std::cref(Cdd_1331r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_2332r_LNP", std::cref(Cdd_2332r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_1111r_LNP", std::cref(Cud1_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_2222r_LNP", std::cref(Cud1_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_3333r_LNP", std::cref(Cud1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_1122r_LNP", std::cref(Cud1_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_1133r_LNP", std::cref(Cud1_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_2233r_LNP", std::cref(Cud1_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_2211r_LNP", std::cref(Cud1_2211r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_3311r_LNP", std::cref(Cud1_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_3322r_LNP", std::cref(Cud1_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_1111r_LNP", std::cref(Cud8_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_2222r_LNP", std::cref(Cud8_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_3333r_LNP", std::cref(Cud8_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_1122r_LNP", std::cref(Cud8_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_1133r_LNP", std::cref(Cud8_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_2233r_LNP", std::cref(Cud8_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_2211r_LNP", std::cref(Cud8_2211r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_3311r_LNP", std::cref(Cud8_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_3322r_LNP", std::cref(Cud8_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_aa11r_LNP", std::cref(Cqu1_aa11r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_aa22r_LNP", std::cref(Cqu1_aa22r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_aa33r_LNP", std::cref(Cqu1_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_3311r_LNP", std::cref(Cqu1_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_3322r_LNP", std::cref(Cqu1_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_3333r_LNP", std::cref(Cqu1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_aa11r_LNP", std::cref(Cqu8_aa11r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_aa22r_LNP", std::cref(Cqu8_aa22r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_aa33r_LNP", std::cref(Cqu8_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_3311r_LNP", std::cref(Cqu8_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_3322r_LNP", std::cref(Cqu8_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_3333r_LNP", std::cref(Cqu8_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd1_aa11r_LNP", std::cref(Cqd1_aa11r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd1_aa22r_LNP", std::cref(Cqd1_aa22r_LNP))); 
    ModelParamMap.insert(std::make_pair("Cqd1_aa33r_LNP", std::cref(Cqd1_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd1_3311r_LNP", std::cref(Cqd1_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd1_3322r_LNP", std::cref(Cqd1_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd1_3333r_LNP", std::cref(Cqd1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_aa11r_LNP", std::cref(Cqd8_aa11r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_aa22r_LNP", std::cref(Cqd8_aa22r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_aa33r_LNP", std::cref(Cqd8_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_3311r_LNP", std::cref(Cqd8_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_3322r_LNP", std::cref(Cqd8_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_3333r_LNP", std::cref(Cqd8_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Lambda_NP", std::cref(Lambda_NP)));
}

bool NPSMEFTd6MFP::Init(const std::map<std::string, double>& DPars) {

    if (SMEFTBasisFlag != "MFP") {
        std::cerr << "Error in NPSMEFTd6MFP::Init() : SMEFT basis flag must be 'MFP' for this model." << std::endl;
        return false;
    }

    return (NPSMEFTd6General::Init(DPars));
}

void NPSMEFTd6MFP::setParameter(const std::string name, const double& value)
{
    /* setParameter() hash table: parameters stored in a plain member are looked up in a hash table. The
       chain of string comparisons used before cost one comparison per parameter of this class
       for every parameter of the base classes passed to Update(). Other cases follow the lookup. */
    static const std::unordered_map<std::string, double NPSMEFTd6MFP::*> members = {
        {"CG_LNP", &NPSMEFTd6MFP::CG_LNP},
        {"CW_LNP", &NPSMEFTd6MFP::CW_LNP},
        {"CHG_LNP", &NPSMEFTd6MFP::CHG_LNP},
        {"CHW_LNP", &NPSMEFTd6MFP::CHW_LNP},
        {"CHB_LNP", &NPSMEFTd6MFP::CHB_LNP},
        {"CHWB_LNP", &NPSMEFTd6MFP::CHWB_LNP},
        {"CHD_LNP", &NPSMEFTd6MFP::CHD_LNP},
        {"CHbox_LNP", &NPSMEFTd6MFP::CHbox_LNP},
        {"CH_LNP", &NPSMEFTd6MFP::CH_LNP},
        {"CHl1_11r_LNP", &NPSMEFTd6MFP::CHl1_11r_LNP},
        {"CHl1_22r_LNP", &NPSMEFTd6MFP::CHl1_22r_LNP},
        {"CHl1_33r_LNP", &NPSMEFTd6MFP::CHl1_33r_LNP},
        {"CHl3_11r_LNP", &NPSMEFTd6MFP::CHl3_11r_LNP},
        {"CHl3_22r_LNP", &NPSMEFTd6MFP::CHl3_22r_LNP},
        {"CHl3_33r_LNP", &NPSMEFTd6MFP::CHl3_33r_LNP},
        {"CHe_11r_LNP", &NPSMEFTd6MFP::CHe_11r_LNP},
        {"CHe_22r_LNP", &NPSMEFTd6MFP::CHe_22r_LNP},
        {"CHe_33r_LNP", &NPSMEFTd6MFP::CHe_33r_LNP},
        {"CHq1_aar_LNP", &NPSMEFTd6MFP::CHq1_aar_LNP},
        {"CHq1_33r_LNP", &NPSMEFTd6MFP::CHq1_33r_LNP},
        {"CHq3_aar_LNP", &NPSMEFTd6MFP::CHq3_aar_LNP},
        {"CHq3_33r_LNP", &NPSMEFTd6MFP::CHq3_33r_LNP},
        {"CHu_11r_LNP", &NPSMEFTd6MFP::CHu_11r_LNP},
        {"CHu_22r_LNP", &NPSMEFTd6MFP::CHu_22r_LNP},
        {"CHu_33r_LNP", &NPSMEFTd6MFP::CHu_33r_LNP},
        {"CHd_11r_LNP", &NPSMEFTd6MFP::CHd_11r_LNP},
        {"CHd_22r_LNP", &NPSMEFTd6MFP::CHd_22r_LNP},
        {"CHd_33r_LNP", &NPSMEFTd6MFP::CHd_33r_LNP},
        {"CHud_11r_LNP", &NPSMEFTd6MFP::CHud_11r_LNP},
        {"CuH_33r_LNP", &NPSMEFTd6MFP::CuH_33r_LNP},
        {"CuG_33r_LNP", &NPSMEFTd6MFP::CuG_33r_LNP},
        {"CuW_33r_LNP", &NPSMEFTd6MFP::CuW_33r_LNP},
        {"CuB_33r_LNP", &NPSMEFTd6MFP::CuB_33r_LNP},
        {"Cll_1111r_LNP", &NPSMEFTd6MFP::Cll_1111r_LNP},
        {"Cll_2222r_LNP", &NPSMEFTd6MFP::Cll_2222r_LNP},
        {"Cll_3333r_LNP", &NPSMEFTd6MFP::Cll_3333r_LNP},
        {"Cll_1122r_LNP", &NPSMEFTd6MFP::Cll_1122r_LNP},
        {"Cll_1133r_LNP", &NPSMEFTd6MFP::Cll_1133r_LNP},
        {"Cll_2233r_LNP", &NPSMEFTd6MFP::Cll_2233r_LNP},
        {"Cll_1221r_LNP", &NPSMEFTd6MFP::Cll_1221r_LNP},
        {"Cll_1331r_LNP", &NPSMEFTd6MFP::Cll_1331r_LNP},
        {"Cll_2332r_LNP", &NPSMEFTd6MFP::Cll_2332r_LNP},
        {"Cll_1213r_LNP", &NPSMEFTd6MFP::Cll_1213r_LNP},
        {"Clq1_11aar_LNP", &NPSMEFTd6MFP::Clq1_11aar_LNP},
        {"Clq1_22aar_LNP", &NPSMEFTd6MFP::Clq1_22aar_LNP},
        {"Clq1_33aar_LNP", &NPSMEFTd6MFP::Clq1_33aar_LNP},
        {"Clq1_1133r_LNP", &NPSMEFTd6MFP::Clq1_1133r_LNP},
        {"Clq1_2233r_LNP", &NPSMEFTd6MFP::Clq1_2233r_LNP},
        {"Clq1_3333r_LNP", &NPSMEFTd6MFP::Clq1_3333r_LNP},
        {"Clq3_11aar_LNP", &NPSMEFTd6MFP::Clq3_11aar_LNP},
        {"Clq3_22aar_LNP", &NPSMEFTd6MFP::Clq3_22aar_LNP},
        {"Clq3_33aar_LNP", &NPSMEFTd6MFP::Clq3_33aar_LNP},
        {"Clq3_1133r_LNP", &NPSMEFTd6MFP::Clq3_1133r_LNP},
        {"Clq3_2233r_LNP", &NPSMEFTd6MFP::Clq3_2233r_LNP},
        {"Clq3_3333r_LNP", &NPSMEFTd6MFP::Clq3_3333r_LNP},
        {"Cee_1111r_LNP", &NPSMEFTd6MFP::Cee_1111r_LNP},
        {"Cee_2222r_LNP", &NPSMEFTd6MFP::Cee_2222r_LNP},
        {"Cee_3333r_LNP", &NPSMEFTd6MFP::Cee_3333r_LNP},
        {"Cee_1122r_LNP", &NPSMEFTd6MFP::Cee_1122r_LNP},
        {"Cee_1133r_LNP", &NPSMEFTd6MFP::Cee_1133r_LNP},
        {"Cee_2233r_LNP", &NPSMEFTd6MFP::Cee_2233r_LNP},
        {"Ceu_1111r_LNP", &NPSMEFTd6MFP::Ceu_1111r_LNP},
        {"Ceu_2222r_LNP", &NPSMEFTd6MFP::Ceu_2222r_LNP},
        {"Ceu_3333r_LNP", &NPSMEFTd6MFP::Ceu_3333r_LNP},
        {"Ceu_1122r_LNP", &NPSMEFTd6MFP::Ceu_1122r_LNP},
        {"Ceu_1133r_LNP", &NPSMEFTd6MFP::Ceu_1133r_LNP},
        {"Ceu_2233r_LNP", &NPSMEFTd6MFP::Ceu_2233r_LNP},
        {"Ceu_2211r_LNP", &NPSMEFTd6MFP::Ceu_2211r_LNP},
        {"Ceu_3311r_LNP", &NPSMEFTd6MFP::Ceu_3311r_LNP},
        {"Ceu_3322r_LNP", &NPSMEFTd6MFP::Ceu_3322r_LNP},
        {"Ceu_1332r_LNP", &NPSMEFTd6MFP::Ceu_1332r_LNP},
        {"Ced_1111r_LNP", &NPSMEFTd6MFP::Ced_1111r_LNP},
        {"Ced_2222r_LNP", &NPSMEFTd6MFP::Ced_2222r_LNP},
        {"Ced_3333r_LNP", &NPSMEFTd6MFP::Ced_3333r_LNP},
        {"Ced_1122r_LNP", &NPSMEFTd6MFP::Ced_1122r_LNP},
        {"Ced_1133r_LNP", &NPSMEFTd6MFP::Ced_1133r_LNP},
        {"Ced_2233r_LNP", &NPSMEFTd6MFP::Ced_2233r_LNP},
        {"Ced_2211r_LNP", &NPSMEFTd6MFP::Ced_2211r_LNP},
        {"Ced_3311r_LNP", &NPSMEFTd6MFP::Ced_3311r_LNP},
        {"Ced_3322r_LNP", &NPSMEFTd6MFP::Ced_3322r_LNP},
        {"Cle_1111r_LNP", &NPSMEFTd6MFP::Cle_1111r_LNP},
        {"Cle_2222r_LNP", &NPSMEFTd6MFP::Cle_2222r_LNP},
        {"Cle_3333r_LNP", &NPSMEFTd6MFP::Cle_3333r_LNP},
        {"Cle_1122r_LNP", &NPSMEFTd6MFP::Cle_1122r_LNP},
        {"Cle_1133r_LNP", &NPSMEFTd6MFP::Cle_1133r_LNP},
        {"Cle_2233r_LNP", &NPSMEFTd6MFP::Cle_2233r_LNP},
        {"Cle_2211r_LNP", &NPSMEFTd6MFP::Cle_2211r_LNP},
        {"Cle_3311r_LNP", &NPSMEFTd6MFP::Cle_3311r_LNP},
        {"Cle_3322r_LNP", &NPSMEFTd6MFP::Cle_3322r_LNP},
        {"Clu_1111r_LNP", &NPSMEFTd6MFP::Clu_1111r_LNP},
        {"Clu_2222r_LNP", &NPSMEFTd6MFP::Clu_2222r_LNP},
        {"Clu_3333r_LNP", &NPSMEFTd6MFP::Clu_3333r_LNP},
        {"Clu_1122r_LNP", &NPSMEFTd6MFP::Clu_1122r_LNP},
        {"Clu_1133r_LNP", &NPSMEFTd6MFP::Clu_1133r_LNP},
        {"Clu_2233r_LNP", &NPSMEFTd6MFP::Clu_2233r_LNP},
        {"Clu_2211r_LNP", &NPSMEFTd6MFP::Clu_2211r_LNP},
        {"Clu_3311r_LNP", &NPSMEFTd6MFP::Clu_3311r_LNP},
        {"Clu_3322r_LNP", &NPSMEFTd6MFP::Clu_3322r_LNP},
        {"Cld_1111r_LNP", &NPSMEFTd6MFP::Cld_1111r_LNP},
        {"Cld_2222r_LNP", &NPSMEFTd6MFP::Cld_2222r_LNP},
        {"Cld_3333r_LNP", &NPSMEFTd6MFP::Cld_3333r_LNP},
        {"Cld_1122r_LNP", &NPSMEFTd6MFP::Cld_1122r_LNP},
        {"Cld_1133r_LNP", &NPSMEFTd6MFP::Cld_1133r_LNP},
        {"Cld_2233r_LNP", &NPSMEFTd6MFP::Cld_2233r_LNP},
        {"Cld_2211r_LNP", &NPSMEFTd6MFP::Cld_2211r_LNP},
        {"Cld_3311r_LNP", &NPSMEFTd6MFP::Cld_3311r_LNP},
        {"Cld_3322r_LNP", &NPSMEFTd6MFP::Cld_3322r_LNP},
        {"Cld_2332r_LNP", &NPSMEFTd6MFP::Cld_2332r_LNP},
        {"Cqe_aa11r_LNP", &NPSMEFTd6MFP::Cqe_aa11r_LNP},
        {"Cqe_aa22r_LNP", &NPSMEFTd6MFP::Cqe_aa22r_LNP},
        {"Cqe_aa33r_LNP", &NPSMEFTd6MFP::Cqe_aa33r_LNP},
        {"Cqe_3311r_LNP", &NPSMEFTd6MFP::Cqe_3311r_LNP},
        {"Cqe_3322r_LNP", &NPSMEFTd6MFP::Cqe_3322r_LNP},
        {"Cqe_3333r_LNP", &NPSMEFTd6MFP::Cqe_3333r_LNP},
        {"Cledq_3333r_LNP", &NPSMEFTd6MFP::Cledq_3333r_LNP},
        {"Cqq1_aabbr_LNP", &NPSMEFTd6MFP::Cqq1_aabbr_LNP},
        {"Cqq1_abbar_LNP", &NPSMEFTd6MFP::Cqq1_abbar_LNP},
        {"Cqq1_a33ar_LNP", &NPSMEFTd6MFP::Cqq1_a33ar_LNP},
        {"Cqq1_aa33r_LNP", &NPSMEFTd6MFP::Cqq1_aa33r_LNP},
        {"Cqq1_3333r_LNP", &NPSMEFTd6MFP::Cqq1_3333r_LNP},
        {"Cqq3_aabbr_LNP", &NPSMEFTd6MFP::Cqq3_aabbr_LNP},
        {"Cqq3_abbar_LNP", &NPSMEFTd6MFP::Cqq3_abbar_LNP},
        {"Cqq3_a33ar_LNP", &NPSMEFTd6MFP::Cqq3_a33ar_LNP},
        {"Cqq3_aa33r_LNP", &NPSMEFTd6MFP::Cqq3_aa33r_LNP},
        {"Cqq3_3333r_LNP", &NPSMEFTd6MFP::Cqq3_3333r_LNP},
        {"Cuu_1111r_LNP", &NPSMEFTd6MFP::Cuu_1111r_LNP},
        {"Cuu_2222r_LNP", &NPSMEFTd6MFP::Cuu_2222r_LNP},
        {"Cuu_3333r_LNP", &NPSMEFTd6MFP::Cuu_3333r_LNP},
        {"Cuu_1122r_LNP", &NPSMEFTd6MFP::Cuu_1122r_LNP},
        {"Cuu_1133r_LNP", &NPSMEFTd6MFP::Cuu_1133r_LNP},
        {"Cuu_2233r_LNP", &NPSMEFTd6MFP::Cuu_2233r_LNP},
        {"Cuu_1221r_LNP", &NPSMEFTd6MFP::Cuu_1221r_LNP},
        {"Cuu_1331r_LNP", &NPSMEFTd6MFP::Cuu_1331r_LNP},
        {"Cuu_2332r_LNP", &NPSMEFTd6MFP::Cuu_2332r_LNP},
        {"Cdd_1111r_LNP", &NPSMEFTd6MFP::Cdd_1111r_LNP},
        {"Cdd_2222r_LNP", &NPSMEFTd6MFP::Cdd_2222r_LNP},
        {"Cdd_3333r_LNP", &NPSMEFTd6MFP::Cdd_3333r_LNP},
        {"Cdd_1122r_LNP", &NPSMEFTd6MFP::Cdd_1122r_LNP},
        {"Cdd_1133r_LNP", &NPSMEFTd6MFP::Cdd_1133r_LNP},
        {"Cdd_2233r_LNP", &NPSMEFTd6MFP::Cdd_2233r_LNP},
        {"Cdd_1221r_LNP", &NPSMEFTd6MFP::Cdd_1221r_LNP},
        {"Cdd_1331r_LNP", &NPSMEFTd6MFP::Cdd_1331r_LNP},
        {"Cdd_2332r_LNP", &NPSMEFTd6MFP::Cdd_2332r_LNP},
        {"Cud1_1111r_LNP", &NPSMEFTd6MFP::Cud1_1111r_LNP},
        {"Cud1_2222r_LNP", &NPSMEFTd6MFP::Cud1_2222r_LNP},
        {"Cud1_3333r_LNP", &NPSMEFTd6MFP::Cud1_3333r_LNP},
        {"Cud1_1122r_LNP", &NPSMEFTd6MFP::Cud1_1122r_LNP},
        {"Cud1_2211r_LNP", &NPSMEFTd6MFP::Cud1_2211r_LNP},
        {"Cud1_1133r_LNP", &NPSMEFTd6MFP::Cud1_1133r_LNP},
        {"Cud1_3311r_LNP", &NPSMEFTd6MFP::Cud1_3311r_LNP},
        {"Cud1_2233r_LNP", &NPSMEFTd6MFP::Cud1_2233r_LNP},
        {"Cud1_3322r_LNP", &NPSMEFTd6MFP::Cud1_3322r_LNP},
        {"Cud8_1111r_LNP", &NPSMEFTd6MFP::Cud8_1111r_LNP},
        {"Cud8_2222r_LNP", &NPSMEFTd6MFP::Cud8_2222r_LNP},
        {"Cud8_3333r_LNP", &NPSMEFTd6MFP::Cud8_3333r_LNP},
        {"Cud8_1122r_LNP", &NPSMEFTd6MFP::Cud8_1122r_LNP},
        {"Cud8_2211r_LNP", &NPSMEFTd6MFP::Cud8_2211r_LNP},
        {"Cud8_1133r_LNP", &NPSMEFTd6MFP::Cud8_1133r_LNP},
        {"Cud8_3311r_LNP", &NPSMEFTd6MFP::Cud8_3311r_LNP},
        {"Cud8_2233r_LNP", &NPSMEFTd6MFP::Cud8_2233r_LNP},
        {"Cud8_3322r_LNP", &NPSMEFTd6MFP::Cud8_3322r_LNP},
        {"Cqu1_aa11r_LNP", &NPSMEFTd6MFP::Cqu1_aa11r_LNP},
        {"Cqu1_aa22r_LNP", &NPSMEFTd6MFP::Cqu1_aa22r_LNP},
        {"Cqu1_aa33r_LNP", &NPSMEFTd6MFP::Cqu1_aa33r_LNP},
        {"Cqu1_3311r_LNP", &NPSMEFTd6MFP::Cqu1_3311r_LNP},
        {"Cqu1_3322r_LNP", &NPSMEFTd6MFP::Cqu1_3322r_LNP},
        {"Cqu1_3333r_LNP", &NPSMEFTd6MFP::Cqu1_3333r_LNP},
        {"Cqu8_aa11r_LNP", &NPSMEFTd6MFP::Cqu8_aa11r_LNP},
        {"Cqu8_aa22r_LNP", &NPSMEFTd6MFP::Cqu8_aa22r_LNP},
        {"Cqu8_aa33r_LNP", &NPSMEFTd6MFP::Cqu8_aa33r_LNP},
        {"Cqu8_3311r_LNP", &NPSMEFTd6MFP::Cqu8_3311r_LNP},
        {"Cqu8_3322r_LNP", &NPSMEFTd6MFP::Cqu8_3322r_LNP},
        {"Cqu8_3333r_LNP", &NPSMEFTd6MFP::Cqu8_3333r_LNP},
        {"Cqd1_aa11r_LNP", &NPSMEFTd6MFP::Cqd1_aa11r_LNP},
        {"Cqd1_aa22r_LNP", &NPSMEFTd6MFP::Cqd1_aa22r_LNP},
        {"Cqd1_aa33r_LNP", &NPSMEFTd6MFP::Cqd1_aa33r_LNP},
        {"Cqd1_3311r_LNP", &NPSMEFTd6MFP::Cqd1_3311r_LNP},
        {"Cqd1_3322r_LNP", &NPSMEFTd6MFP::Cqd1_3322r_LNP},
        {"Cqd1_3333r_LNP", &NPSMEFTd6MFP::Cqd1_3333r_LNP},
        {"Cqd8_aa11r_LNP", &NPSMEFTd6MFP::Cqd8_aa11r_LNP},
        {"Cqd8_aa22r_LNP", &NPSMEFTd6MFP::Cqd8_aa22r_LNP},
        {"Cqd8_aa33r_LNP", &NPSMEFTd6MFP::Cqd8_aa33r_LNP},
        {"Cqd8_3311r_LNP", &NPSMEFTd6MFP::Cqd8_3311r_LNP},
        {"Cqd8_3322r_LNP", &NPSMEFTd6MFP::Cqd8_3322r_LNP},
        {"Cqd8_3333r_LNP", &NPSMEFTd6MFP::Cqd8_3333r_LNP},
        {"Lambda_NP", &NPSMEFTd6MFP::Lambda_NP},
    };

    const std::unordered_map<std::string, double NPSMEFTd6MFP::*>::const_iterator it = members.find(name);
    if (it != members.end())
        this->*(it->second) = value;
    else
        NPSMEFTd6General::setParameter(name, value);
}


void NPSMEFTd6MFP::setNPSMEFTd6GeneralParameters()
{
    // Map MFP aggregate parameters to individual-index WC in NPSMEFTd6General.
    // Only parameters that are computed from aggregates are set here;
    // direct inputs (fully-indexed WC in NPSMEFTd6MFPVars) are set by setParameter.

    // CHq1, CHq3: light-quark SU(2) aggregate → gen 1 and gen 2
    CHq1_11r_LNP = CHq1_aar_LNP;
    CHq1_22r_LNP = CHq1_aar_LNP;

    CHq3_11r_LNP = CHq3_aar_LNP;
    CHq3_22r_LNP = CHq3_aar_LNP;

    // Clq1: l independent per generation; q has SU(2) → gen 1 = gen 2
    Clq1_1111r_LNP = Clq1_11aar_LNP;
    Clq1_1122r_LNP = Clq1_11aar_LNP;

    Clq1_2211r_LNP = Clq1_22aar_LNP;
    Clq1_2222r_LNP = Clq1_22aar_LNP;

    Clq1_3311r_LNP = Clq1_33aar_LNP;
    Clq1_3322r_LNP = Clq1_33aar_LNP;

    // Clq3: same structure as Clq1
    Clq3_1111r_LNP = Clq3_11aar_LNP;
    Clq3_1122r_LNP = Clq3_11aar_LNP;

    Clq3_2211r_LNP = Clq3_22aar_LNP;
    Clq3_2222r_LNP = Clq3_22aar_LNP;

    Clq3_3311r_LNP = Clq3_33aar_LNP;
    Clq3_3322r_LNP = Clq3_33aar_LNP;

    // Cqe: q has SU(2) aggregate; e independent per generation
    Cqe_1111r_LNP = Cqe_aa11r_LNP;
    Cqe_2211r_LNP = Cqe_aa11r_LNP;

    Cqe_1122r_LNP = Cqe_aa22r_LNP;
    Cqe_2222r_LNP = Cqe_aa22r_LNP;

    Cqe_1133r_LNP = Cqe_aa33r_LNP;
    Cqe_2233r_LNP = Cqe_aa33r_LNP;

    // Cqq1: light-light and light-top sectors
    Cqq1_1111r_LNP = Cqq1_aabbr_LNP + Cqq1_abbar_LNP;
    Cqq1_2222r_LNP = Cqq1_aabbr_LNP + Cqq1_abbar_LNP;

    Cqq1_1122r_LNP = Cqq1_aabbr_LNP;

    Cqq1_1221r_LNP = Cqq1_abbar_LNP;

    Cqq1_1331r_LNP = Cqq1_a33ar_LNP;
    Cqq1_2332r_LNP = Cqq1_a33ar_LNP;

    Cqq1_1133r_LNP = Cqq1_aa33r_LNP;
    Cqq1_2233r_LNP = Cqq1_aa33r_LNP;

    // Cqq3: same structure as Cqq1
    Cqq3_1111r_LNP = Cqq3_aabbr_LNP + Cqq3_abbar_LNP;
    Cqq3_2222r_LNP = Cqq3_aabbr_LNP + Cqq3_abbar_LNP;

    Cqq3_1122r_LNP = Cqq3_aabbr_LNP;

    Cqq3_1221r_LNP = Cqq3_abbar_LNP;

    Cqq3_1331r_LNP = Cqq3_a33ar_LNP;
    Cqq3_2332r_LNP = Cqq3_a33ar_LNP;

    Cqq3_1133r_LNP = Cqq3_aa33r_LNP;
    Cqq3_2233r_LNP = Cqq3_aa33r_LNP;

    // Cqu1: q=light U(2) aggregate; u independent per generation
    Cqu1_1111r_LNP = Cqu1_aa11r_LNP;
    Cqu1_2211r_LNP = Cqu1_aa11r_LNP;

    Cqu1_1122r_LNP = Cqu1_aa22r_LNP;
    Cqu1_2222r_LNP = Cqu1_aa22r_LNP;

    Cqu1_1133r_LNP = Cqu1_aa33r_LNP;
    Cqu1_2233r_LNP = Cqu1_aa33r_LNP;

    // Cqu8: same structure as Cqu1
    Cqu8_1111r_LNP = Cqu8_aa11r_LNP;
    Cqu8_2211r_LNP = Cqu8_aa11r_LNP;

    Cqu8_1122r_LNP = Cqu8_aa22r_LNP;
    Cqu8_2222r_LNP = Cqu8_aa22r_LNP;

    Cqu8_1133r_LNP = Cqu8_aa33r_LNP;
    Cqu8_2233r_LNP = Cqu8_aa33r_LNP;

    // Cqd1: q=light U(2) aggregate; d independent per generation
    Cqd1_1111r_LNP = Cqd1_aa11r_LNP;
    Cqd1_2211r_LNP = Cqd1_aa11r_LNP;

    Cqd1_1122r_LNP = Cqd1_aa22r_LNP;
    Cqd1_2222r_LNP = Cqd1_aa22r_LNP;

    Cqd1_1133r_LNP = Cqd1_aa33r_LNP;
    Cqd1_2233r_LNP = Cqd1_aa33r_LNP;

    // Cqd8: same structure as Cqd1
    Cqd8_1111r_LNP = Cqd8_aa11r_LNP;
    Cqd8_2211r_LNP = Cqd8_aa11r_LNP;

    Cqd8_1122r_LNP = Cqd8_aa22r_LNP;
    Cqd8_2222r_LNP = Cqd8_aa22r_LNP;

    Cqd8_1133r_LNP = Cqd8_aa33r_LNP;
    Cqd8_2233r_LNP = Cqd8_aa33r_LNP;
}



bool NPSMEFTd6MFP::PostUpdate()
{
    GenerateSMInitialConditions();
    
    setNPSMEFTd6GeneralParameters();
    
    if (!NPSMEFTd6General::PostUpdate()) return (false);
    
    return (true);
        
}
