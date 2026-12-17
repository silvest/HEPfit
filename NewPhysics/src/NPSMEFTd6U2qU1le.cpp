/* 
 * Copyright (C) 2012 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 * 
 * Created on 18 September 2023, 16:23
 * 
 */


#include "NPSMEFTd6U2qU1le.h"
#include <unordered_map>



std::string NPSMEFTd6U2qU1le::NPSMEFTd6U2qU1leVars[NNPSMEFTd6U2qU1leVars] = {
    "CG_LNP", "CW_LNP", "CHG_LNP", "CHW_LNP", "CHB_LNP", "CHWB_LNP", "CHD_LNP", "CHbox_LNP", "CH_LNP",
    "CHl1_11r_LNP", "CHl1_22r_LNP", "CHl1_33r_LNP", "CHl3_11r_LNP", "CHl3_22r_LNP", "CHl3_33r_LNP", "CHe_11r_LNP", "CHe_22r_LNP", "CHe_33r_LNP",
    "CHq1_aar_LNP", "CHq1_33r_LNP", "CHq3_aar_LNP", "CHq3_33r_LNP", "CHu_aar_LNP", "CHu_33r_LNP",
    "CHd_aar_LNP", "CHd_33r_LNP", "CHud_33r_LNP",
    "CeH_11r_LNP", "CeH_22r_LNP", "CeH_33r_LNP",
    "CuH_33r_LNP",
    "CdH_33r_LNP",
    "CuG_33r_LNP", "CuW_33r_LNP", "CuB_33r_LNP",
    "CdG_33r_LNP", "CdW_33r_LNP", "CdB_33r_LNP",
    "CeW_11r_LNP", "CeW_22r_LNP", "CeW_33r_LNP", "CeB_11r_LNP", "CeB_22r_LNP", "CeB_33r_LNP",
    "Cll_1111r_LNP", "Cll_1122r_LNP", "Cll_1221r_LNP", "Cll_1133r_LNP", "Cll_1331r_LNP",
    "Cll_2222r_LNP", "Cll_2233r_LNP", "Cll_2332r_LNP",
    "Cll_3333r_LNP",
    "Clq1_11aar_LNP", "Clq1_22aar_LNP", "Clq1_1133r_LNP", "Clq1_2233r_LNP", "Clq1_33aar_LNP", "Clq1_3333r_LNP",
    "Clq3_11aar_LNP", "Clq3_22aar_LNP", "Clq3_1133r_LNP", "Clq3_2233r_LNP", "Clq3_33aar_LNP", "Clq3_3333r_LNP",
    "Cee_1111r_LNP", "Cee_1122r_LNP", "Cee_1133r_LNP", "Cee_2222r_LNP", "Cee_2233r_LNP", "Cee_3333r_LNP",
    "Ceu_11aar_LNP", "Ceu_22aar_LNP", "Ceu_1133r_LNP", "Ceu_2233r_LNP", "Ceu_33aar_LNP", "Ceu_3333r_LNP",
    "Ced_11aar_LNP", "Ced_22aar_LNP", "Ced_1133r_LNP", "Ced_2233r_LNP", "Ced_33aar_LNP", "Ced_3333r_LNP",
    "Cle_1111r_LNP", "Cle_1122r_LNP", "Cle_2211r_LNP", "Cle_1221r_LNP", "Cle_1133r_LNP", "Cle_3311r_LNP", "Cle_1331r_LNP",
    "Cle_2222r_LNP","Cle_2233r_LNP", "Cle_3322r_LNP", "Cle_2332r_LNP", 
    "Cle_3333r_LNP",
    "Clu_11aar_LNP", "Clu_22aar_LNP", "Clu_1133r_LNP", "Clu_2233r_LNP", "Clu_33aar_LNP", "Clu_3333r_LNP",
    "Cld_11aar_LNP", "Cld_22aar_LNP", "Cld_1133r_LNP", "Cld_2233r_LNP", "Cld_33aar_LNP", "Cld_3333r_LNP",
    "Cqe_aa11r_LNP", "Cqe_aa22r_LNP", "Cqe_aa33r_LNP", "Cqe_3311r_LNP", "Cqe_3322r_LNP", "Cqe_3333r_LNP",
    "Cledq_1133r_LNP","Cledq_2233r_LNP","Cledq_3333r_LNP",
    "Cqq1_aabbr_LNP", "Cqq1_abbar_LNP", "Cqq1_aa33r_LNP", "Cqq1_a33ar_LNP", "Cqq1_3333r_LNP",
    "Cqq3_aabbr_LNP", "Cqq3_abbar_LNP", "Cqq3_aa33r_LNP", "Cqq3_a33ar_LNP", "Cqq3_3333r_LNP",
    "Cuu_aabbr_LNP", "Cuu_abbar_LNP", "Cuu_aa33r_LNP", "Cuu_a33ar_LNP", "Cuu_3333r_LNP",
    "Cdd_aabbr_LNP", "Cdd_abbar_LNP", "Cdd_aa33r_LNP", "Cdd_a33ar_LNP", "Cdd_3333r_LNP",
    "Cud1_aabbr_LNP", "Cud1_aa33r_LNP", "Cud1_33aar_LNP", "Cud1_3333r_LNP", "Cud8_aabbr_LNP", "Cud8_aa33r_LNP", "Cud8_33aar_LNP", "Cud8_3333r_LNP",
    "Cqu1_aabbr_LNP", "Cqu1_aa33r_LNP", "Cqu1_33aar_LNP", "Cqu1_3333r_LNP", "Cqu8_aabbr_LNP", "Cqu8_aa33r_LNP", "Cqu8_33aar_LNP", "Cqu8_3333r_LNP",
    "Cqd1_aabbr_LNP", "Cqd1_aa33r_LNP", "Cqd1_33aar_LNP", "Cqd1_3333r_LNP", "Cqd8_aabbr_LNP", "Cqd8_aa33r_LNP", "Cqd8_33aar_LNP", "Cqd8_3333r_LNP",
    "Cquqd1_3333r_LNP", "Cquqd8_3333r_LNP", 
    "Clequ1_1133r_LNP", "Clequ1_2233r_LNP", "Clequ1_3333r_LNP", 
    "Clequ3_1133r_LNP", "Clequ3_2233r_LNP", "Clequ3_3333r_LNP", 
    "Lambda_NP"
};

NPSMEFTd6U2qU1le::NPSMEFTd6U2qU1le()
: NPSMEFTd6General() {
    setModelName("NPSMEFTd6U2qU1le");
    restrictWilsonCoefficientInputs(NPSMEFTd6U2qU1leVars);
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
    ModelParamMap.insert(std::make_pair("CHu_aar_LNP", std::cref(CHu_aar_LNP)));
    ModelParamMap.insert(std::make_pair("CHu_33r_LNP", std::cref(CHu_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CHd_aar_LNP", std::cref(CHd_aar_LNP)));
    ModelParamMap.insert(std::make_pair("CHd_33r_LNP", std::cref(CHd_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CHud_33r_LNP", std::cref(CHud_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CeH_11r_LNP", std::cref(CeH_11r_LNP)));
    ModelParamMap.insert(std::make_pair("CeH_22r_LNP", std::cref(CeH_22r_LNP)));
    ModelParamMap.insert(std::make_pair("CeH_33r_LNP", std::cref(CeH_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CuH_33r_LNP", std::cref(CuH_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CdH_33r_LNP", std::cref(CdH_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CuG_33r_LNP", std::cref(CuG_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CuW_33r_LNP", std::cref(CuW_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CuB_33r_LNP", std::cref(CuB_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CdG_33r_LNP", std::cref(CdG_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CdW_33r_LNP", std::cref(CdW_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CdB_33r_LNP", std::cref(CdB_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CeW_11r_LNP", std::cref(CeW_11r_LNP)));
    ModelParamMap.insert(std::make_pair("CeW_22r_LNP", std::cref(CeW_22r_LNP)));
    ModelParamMap.insert(std::make_pair("CeW_33r_LNP", std::cref(CeW_33r_LNP)));
    ModelParamMap.insert(std::make_pair("CeB_11r_LNP", std::cref(CeB_11r_LNP)));
    ModelParamMap.insert(std::make_pair("CeB_22r_LNP", std::cref(CeB_22r_LNP)));
    ModelParamMap.insert(std::make_pair("CeB_33r_LNP", std::cref(CeB_33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1111r_LNP", std::cref(Cll_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1122r_LNP", std::cref(Cll_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1221r_LNP", std::cref(Cll_1221r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1133r_LNP", std::cref(Cll_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_1331r_LNP", std::cref(Cll_1331r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_2222r_LNP", std::cref(Cll_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_2233r_LNP", std::cref(Cll_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_2332r_LNP", std::cref(Cll_2332r_LNP)));
    ModelParamMap.insert(std::make_pair("Cll_3333r_LNP", std::cref(Cll_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_11aar_LNP", std::cref(Clq1_11aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_22aar_LNP", std::cref(Clq1_22aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_1133r_LNP", std::cref(Clq1_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_2233r_LNP", std::cref(Clq1_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_33aar_LNP", std::cref(Clq1_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq1_3333r_LNP", std::cref(Clq1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_11aar_LNP", std::cref(Clq3_11aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_22aar_LNP", std::cref(Clq3_22aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_1133r_LNP", std::cref(Clq3_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_2233r_LNP", std::cref(Clq3_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_33aar_LNP", std::cref(Clq3_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clq3_3333r_LNP", std::cref(Clq3_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_1111r_LNP", std::cref(Cee_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_1122r_LNP", std::cref(Cee_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_1133r_LNP", std::cref(Cee_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_2222r_LNP", std::cref(Cee_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_2233r_LNP", std::cref(Cee_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cee_3333r_LNP", std::cref(Cee_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_11aar_LNP", std::cref(Ceu_11aar_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_22aar_LNP", std::cref(Ceu_22aar_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_1133r_LNP", std::cref(Ceu_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_2233r_LNP", std::cref(Ceu_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_33aar_LNP", std::cref(Ceu_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Ceu_3333r_LNP", std::cref(Ceu_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_11aar_LNP", std::cref(Ced_11aar_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_22aar_LNP", std::cref(Ced_22aar_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_1133r_LNP", std::cref(Ced_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_2233r_LNP", std::cref(Ced_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_33aar_LNP", std::cref(Ced_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Ced_3333r_LNP", std::cref(Ced_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_1111r_LNP", std::cref(Cle_1111r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_1122r_LNP", std::cref(Cle_1122r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_2211r_LNP", std::cref(Cle_2211r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_1221r_LNP", std::cref(Cle_1221r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_1133r_LNP", std::cref(Cle_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_3311r_LNP", std::cref(Cle_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_1331r_LNP", std::cref(Cle_1331r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_2222r_LNP", std::cref(Cle_2222r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_2233r_LNP", std::cref(Cle_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_3322r_LNP", std::cref(Cle_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_2332r_LNP", std::cref(Cle_2332r_LNP)));
    ModelParamMap.insert(std::make_pair("Cle_3333r_LNP", std::cref(Cle_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_11aar_LNP", std::cref(Clu_11aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_22aar_LNP", std::cref(Clu_22aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_1133r_LNP", std::cref(Clu_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_2233r_LNP", std::cref(Clu_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_33aar_LNP", std::cref(Clu_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Clu_3333r_LNP", std::cref(Clu_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_11aar_LNP", std::cref(Cld_11aar_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_22aar_LNP", std::cref(Cld_22aar_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_1133r_LNP", std::cref(Cld_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_2233r_LNP", std::cref(Cld_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_33aar_LNP", std::cref(Cld_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Cld_3333r_LNP", std::cref(Cld_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_aa11r_LNP", std::cref(Cqe_aa11r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_aa22r_LNP", std::cref(Cqe_aa22r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_aa33r_LNP", std::cref(Cqe_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_3311r_LNP", std::cref(Cqe_3311r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_3322r_LNP", std::cref(Cqe_3322r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqe_3333r_LNP", std::cref(Cqe_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cledq_1133r_LNP", std::cref(Cledq_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Cledq_2233r_LNP", std::cref(Cledq_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Cledq_3333r_LNP", std::cref(Cledq_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq1_aabbr_LNP", std::cref(Cqq1_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq1_abbar_LNP", std::cref(Cqq1_abbar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq1_aa33r_LNP", std::cref(Cqq1_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq1_a33ar_LNP", std::cref(Cqq1_a33ar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq1_3333r_LNP", std::cref(Cqq1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_aabbr_LNP", std::cref(Cqq3_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_abbar_LNP", std::cref(Cqq3_abbar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_aa33r_LNP", std::cref(Cqq3_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_a33ar_LNP", std::cref(Cqq3_a33ar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqq3_3333r_LNP", std::cref(Cqq3_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_aabbr_LNP", std::cref(Cuu_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_abbar_LNP", std::cref(Cuu_abbar_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_aa33r_LNP", std::cref(Cuu_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_a33ar_LNP", std::cref(Cuu_a33ar_LNP)));
    ModelParamMap.insert(std::make_pair("Cuu_3333r_LNP", std::cref(Cuu_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_aabbr_LNP", std::cref(Cdd_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_abbar_LNP", std::cref(Cdd_abbar_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_aa33r_LNP", std::cref(Cdd_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_a33ar_LNP", std::cref(Cdd_a33ar_LNP)));
    ModelParamMap.insert(std::make_pair("Cdd_3333r_LNP", std::cref(Cdd_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_aabbr_LNP", std::cref(Cud1_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_aa33r_LNP", std::cref(Cud1_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_33aar_LNP", std::cref(Cud1_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Cud1_3333r_LNP", std::cref(Cud1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_aabbr_LNP", std::cref(Cud8_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_aa33r_LNP", std::cref(Cud8_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_33aar_LNP", std::cref(Cud8_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Cud8_3333r_LNP", std::cref(Cud8_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_aabbr_LNP", std::cref(Cqu1_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_aa33r_LNP", std::cref(Cqu1_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_33aar_LNP", std::cref(Cqu1_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu1_3333r_LNP", std::cref(Cqu1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_aabbr_LNP", std::cref(Cqu8_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_aa33r_LNP", std::cref(Cqu8_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_33aar_LNP", std::cref(Cqu8_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqu8_3333r_LNP", std::cref(Cqu8_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd1_aabbr_LNP", std::cref(Cqd1_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd1_aa33r_LNP", std::cref(Cqd1_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd1_33aar_LNP", std::cref(Cqd1_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd1_3333r_LNP", std::cref(Cqd1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_aabbr_LNP", std::cref(Cqd8_aabbr_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_aa33r_LNP", std::cref(Cqd8_aa33r_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_33aar_LNP", std::cref(Cqd8_33aar_LNP)));
    ModelParamMap.insert(std::make_pair("Cqd8_3333r_LNP", std::cref(Cqd8_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cquqd1_3333r_LNP", std::cref(Cquqd1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Cquqd8_3333r_LNP", std::cref(Cquqd8_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Clequ1_1133r_LNP", std::cref(Clequ1_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Clequ1_2233r_LNP", std::cref(Clequ1_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Clequ1_3333r_LNP", std::cref(Clequ1_3333r_LNP)));
    ModelParamMap.insert(std::make_pair("Clequ3_1133r_LNP", std::cref(Clequ3_1133r_LNP)));
    ModelParamMap.insert(std::make_pair("Clequ3_2233r_LNP", std::cref(Clequ3_2233r_LNP)));
    ModelParamMap.insert(std::make_pair("Clequ3_3333r_LNP", std::cref(Clequ3_3333r_LNP)));
    
}



void NPSMEFTd6U2qU1le::setParameter(const std::string name, const double& value)
{
    /* setParameter() hash table: parameters stored in a plain member are looked up in a hash table. The
       chain of string comparisons used before cost one comparison per parameter of this class
       for every parameter of the base classes passed to Update(). Other cases follow the lookup. */
    static const std::unordered_map<std::string, double NPSMEFTd6U2qU1le::*> members = {
        {"CG_LNP", &NPSMEFTd6U2qU1le::CG_LNP},
        {"CW_LNP", &NPSMEFTd6U2qU1le::CW_LNP},
        {"CHG_LNP", &NPSMEFTd6U2qU1le::CHG_LNP},
        {"CHW_LNP", &NPSMEFTd6U2qU1le::CHW_LNP},
        {"CHB_LNP", &NPSMEFTd6U2qU1le::CHB_LNP},
        {"CHWB_LNP", &NPSMEFTd6U2qU1le::CHWB_LNP},
        {"CHD_LNP", &NPSMEFTd6U2qU1le::CHD_LNP},
        {"CHbox_LNP", &NPSMEFTd6U2qU1le::CHbox_LNP},
        {"CH_LNP", &NPSMEFTd6U2qU1le::CH_LNP},
        {"CHl1_11r_LNP", &NPSMEFTd6U2qU1le::CHl1_11r_LNP},
        {"CHl1_22r_LNP", &NPSMEFTd6U2qU1le::CHl1_22r_LNP},
        {"CHl1_33r_LNP", &NPSMEFTd6U2qU1le::CHl1_33r_LNP},
        {"CHl3_11r_LNP", &NPSMEFTd6U2qU1le::CHl3_11r_LNP},
        {"CHl3_22r_LNP", &NPSMEFTd6U2qU1le::CHl3_22r_LNP},
        {"CHl3_33r_LNP", &NPSMEFTd6U2qU1le::CHl3_33r_LNP},
        {"CHe_11r_LNP", &NPSMEFTd6U2qU1le::CHe_11r_LNP},
        {"CHe_22r_LNP", &NPSMEFTd6U2qU1le::CHe_22r_LNP},
        {"CHe_33r_LNP", &NPSMEFTd6U2qU1le::CHe_33r_LNP},
        {"CHq1_aar_LNP", &NPSMEFTd6U2qU1le::CHq1_aar_LNP},
        {"CHq1_33r_LNP", &NPSMEFTd6U2qU1le::CHq1_33r_LNP},
        {"CHq3_aar_LNP", &NPSMEFTd6U2qU1le::CHq3_aar_LNP},
        {"CHq3_33r_LNP", &NPSMEFTd6U2qU1le::CHq3_33r_LNP},
        {"CHu_aar_LNP", &NPSMEFTd6U2qU1le::CHu_aar_LNP},
        {"CHu_33r_LNP", &NPSMEFTd6U2qU1le::CHu_33r_LNP},
        {"CHd_aar_LNP", &NPSMEFTd6U2qU1le::CHd_aar_LNP},
        {"CHd_33r_LNP", &NPSMEFTd6U2qU1le::CHd_33r_LNP},
        {"CHud_33r_LNP", &NPSMEFTd6U2qU1le::CHud_33r_LNP},
        {"CeH_11r_LNP", &NPSMEFTd6U2qU1le::CeH_11r_LNP},
        {"CeH_22r_LNP", &NPSMEFTd6U2qU1le::CeH_22r_LNP},
        {"CeH_33r_LNP", &NPSMEFTd6U2qU1le::CeH_33r_LNP},
        {"CuH_33r_LNP", &NPSMEFTd6U2qU1le::CuH_33r_LNP},
        {"CdH_33r_LNP", &NPSMEFTd6U2qU1le::CdH_33r_LNP},
        {"CuG_33r_LNP", &NPSMEFTd6U2qU1le::CuG_33r_LNP},
        {"CuW_33r_LNP", &NPSMEFTd6U2qU1le::CuW_33r_LNP},
        {"CuB_33r_LNP", &NPSMEFTd6U2qU1le::CuB_33r_LNP},
        {"CdG_33r_LNP", &NPSMEFTd6U2qU1le::CdG_33r_LNP},
        {"CdW_33r_LNP", &NPSMEFTd6U2qU1le::CdW_33r_LNP},
        {"CdB_33r_LNP", &NPSMEFTd6U2qU1le::CdB_33r_LNP},
        {"CeW_11r_LNP", &NPSMEFTd6U2qU1le::CeW_11r_LNP},
        {"CeW_22r_LNP", &NPSMEFTd6U2qU1le::CeW_22r_LNP},
        {"CeW_33r_LNP", &NPSMEFTd6U2qU1le::CeW_33r_LNP},
        {"CeB_11r_LNP", &NPSMEFTd6U2qU1le::CeB_11r_LNP},
        {"CeB_22r_LNP", &NPSMEFTd6U2qU1le::CeB_22r_LNP},
        {"CeB_33r_LNP", &NPSMEFTd6U2qU1le::CeB_33r_LNP},
        {"Cll_1111r_LNP", &NPSMEFTd6U2qU1le::Cll_1111r_LNP},
        {"Cll_1122r_LNP", &NPSMEFTd6U2qU1le::Cll_1122r_LNP},
        {"Cll_1221r_LNP", &NPSMEFTd6U2qU1le::Cll_1221r_LNP},
        {"Cll_1133r_LNP", &NPSMEFTd6U2qU1le::Cll_1133r_LNP},
        {"Cll_1331r_LNP", &NPSMEFTd6U2qU1le::Cll_1331r_LNP},
        {"Cll_2222r_LNP", &NPSMEFTd6U2qU1le::Cll_2222r_LNP},
        {"Cll_2233r_LNP", &NPSMEFTd6U2qU1le::Cll_2233r_LNP},
        {"Cll_2332r_LNP", &NPSMEFTd6U2qU1le::Cll_2332r_LNP},
        {"Cll_3333r_LNP", &NPSMEFTd6U2qU1le::Cll_3333r_LNP},
        {"Clq1_11aar_LNP", &NPSMEFTd6U2qU1le::Clq1_11aar_LNP},
        {"Clq1_22aar_LNP", &NPSMEFTd6U2qU1le::Clq1_22aar_LNP},
        {"Clq1_1133r_LNP", &NPSMEFTd6U2qU1le::Clq1_1133r_LNP},
        {"Clq1_2233r_LNP", &NPSMEFTd6U2qU1le::Clq1_2233r_LNP},
        {"Clq1_33aar_LNP", &NPSMEFTd6U2qU1le::Clq1_33aar_LNP},
        {"Clq1_3333r_LNP", &NPSMEFTd6U2qU1le::Clq1_3333r_LNP},
        {"Clq3_11aar_LNP", &NPSMEFTd6U2qU1le::Clq3_11aar_LNP},
        {"Clq3_22aar_LNP", &NPSMEFTd6U2qU1le::Clq3_22aar_LNP},
        {"Clq3_1133r_LNP", &NPSMEFTd6U2qU1le::Clq3_1133r_LNP},
        {"Clq3_2233r_LNP", &NPSMEFTd6U2qU1le::Clq3_2233r_LNP},
        {"Clq3_33aar_LNP", &NPSMEFTd6U2qU1le::Clq3_33aar_LNP},
        {"Clq3_3333r_LNP", &NPSMEFTd6U2qU1le::Clq3_3333r_LNP},
        {"Cee_1111r_LNP", &NPSMEFTd6U2qU1le::Cee_1111r_LNP},
        {"Cee_1122r_LNP", &NPSMEFTd6U2qU1le::Cee_1122r_LNP},
        {"Cee_1133r_LNP", &NPSMEFTd6U2qU1le::Cee_1133r_LNP},
        {"Cee_2222r_LNP", &NPSMEFTd6U2qU1le::Cee_2222r_LNP},
        {"Cee_2233r_LNP", &NPSMEFTd6U2qU1le::Cee_2233r_LNP},
        {"Cee_3333r_LNP", &NPSMEFTd6U2qU1le::Cee_3333r_LNP},
        {"Ceu_11aar_LNP", &NPSMEFTd6U2qU1le::Ceu_11aar_LNP},
        {"Ceu_22aar_LNP", &NPSMEFTd6U2qU1le::Ceu_22aar_LNP},
        {"Ceu_1133r_LNP", &NPSMEFTd6U2qU1le::Ceu_1133r_LNP},
        {"Ceu_2233r_LNP", &NPSMEFTd6U2qU1le::Ceu_2233r_LNP},
        {"Ceu_33aar_LNP", &NPSMEFTd6U2qU1le::Ceu_33aar_LNP},
        {"Ceu_3333r_LNP", &NPSMEFTd6U2qU1le::Ceu_3333r_LNP},
        {"Ced_11aar_LNP", &NPSMEFTd6U2qU1le::Ced_11aar_LNP},
        {"Ced_22aar_LNP", &NPSMEFTd6U2qU1le::Ced_22aar_LNP},
        {"Ced_1133r_LNP", &NPSMEFTd6U2qU1le::Ced_1133r_LNP},
        {"Ced_2233r_LNP", &NPSMEFTd6U2qU1le::Ced_2233r_LNP},
        {"Ced_33aar_LNP", &NPSMEFTd6U2qU1le::Ced_33aar_LNP},
        {"Ced_3333r_LNP", &NPSMEFTd6U2qU1le::Ced_3333r_LNP},
        {"Cle_1111r_LNP", &NPSMEFTd6U2qU1le::Cle_1111r_LNP},
        {"Cle_1122r_LNP", &NPSMEFTd6U2qU1le::Cle_1122r_LNP},
        {"Cle_2211r_LNP", &NPSMEFTd6U2qU1le::Cle_2211r_LNP},
        {"Cle_1221r_LNP", &NPSMEFTd6U2qU1le::Cle_1221r_LNP},
        {"Cle_1133r_LNP", &NPSMEFTd6U2qU1le::Cle_1133r_LNP},
        {"Cle_3311r_LNP", &NPSMEFTd6U2qU1le::Cle_3311r_LNP},
        {"Cle_1331r_LNP", &NPSMEFTd6U2qU1le::Cle_1331r_LNP},
        {"Cle_2222r_LNP", &NPSMEFTd6U2qU1le::Cle_2222r_LNP},
        {"Cle_2233r_LNP", &NPSMEFTd6U2qU1le::Cle_2233r_LNP},
        {"Cle_3322r_LNP", &NPSMEFTd6U2qU1le::Cle_3322r_LNP},
        {"Cle_2332r_LNP", &NPSMEFTd6U2qU1le::Cle_2332r_LNP},
        {"Cle_3333r_LNP", &NPSMEFTd6U2qU1le::Cle_3333r_LNP},
        {"Clu_11aar_LNP", &NPSMEFTd6U2qU1le::Clu_11aar_LNP},
        {"Clu_22aar_LNP", &NPSMEFTd6U2qU1le::Clu_22aar_LNP},
        {"Clu_1133r_LNP", &NPSMEFTd6U2qU1le::Clu_1133r_LNP},
        {"Clu_2233r_LNP", &NPSMEFTd6U2qU1le::Clu_2233r_LNP},
        {"Clu_33aar_LNP", &NPSMEFTd6U2qU1le::Clu_33aar_LNP},
        {"Clu_3333r_LNP", &NPSMEFTd6U2qU1le::Clu_3333r_LNP},
        {"Cld_11aar_LNP", &NPSMEFTd6U2qU1le::Cld_11aar_LNP},
        {"Cld_22aar_LNP", &NPSMEFTd6U2qU1le::Cld_22aar_LNP},
        {"Cld_1133r_LNP", &NPSMEFTd6U2qU1le::Cld_1133r_LNP},
        {"Cld_2233r_LNP", &NPSMEFTd6U2qU1le::Cld_2233r_LNP},
        {"Cld_33aar_LNP", &NPSMEFTd6U2qU1le::Cld_33aar_LNP},
        {"Cld_3333r_LNP", &NPSMEFTd6U2qU1le::Cld_3333r_LNP},
        {"Cqe_aa11r_LNP", &NPSMEFTd6U2qU1le::Cqe_aa11r_LNP},
        {"Cqe_aa22r_LNP", &NPSMEFTd6U2qU1le::Cqe_aa22r_LNP},
        {"Cqe_aa33r_LNP", &NPSMEFTd6U2qU1le::Cqe_aa33r_LNP},
        {"Cqe_3311r_LNP", &NPSMEFTd6U2qU1le::Cqe_3311r_LNP},
        {"Cqe_3322r_LNP", &NPSMEFTd6U2qU1le::Cqe_3322r_LNP},
        {"Cqe_3333r_LNP", &NPSMEFTd6U2qU1le::Cqe_3333r_LNP},
        {"Cledq_1133r_LNP", &NPSMEFTd6U2qU1le::Cledq_1133r_LNP},
        {"Cledq_2233r_LNP", &NPSMEFTd6U2qU1le::Cledq_2233r_LNP},
        {"Cledq_3333r_LNP", &NPSMEFTd6U2qU1le::Cledq_3333r_LNP},
        {"Cqq1_aabbr_LNP", &NPSMEFTd6U2qU1le::Cqq1_aabbr_LNP},
        {"Cqq1_abbar_LNP", &NPSMEFTd6U2qU1le::Cqq1_abbar_LNP},
        {"Cqq1_aa33r_LNP", &NPSMEFTd6U2qU1le::Cqq1_aa33r_LNP},
        {"Cqq1_a33ar_LNP", &NPSMEFTd6U2qU1le::Cqq1_a33ar_LNP},
        {"Cqq1_3333r_LNP", &NPSMEFTd6U2qU1le::Cqq1_3333r_LNP},
        {"Cqq3_aabbr_LNP", &NPSMEFTd6U2qU1le::Cqq3_aabbr_LNP},
        {"Cqq3_abbar_LNP", &NPSMEFTd6U2qU1le::Cqq3_abbar_LNP},
        {"Cqq3_aa33r_LNP", &NPSMEFTd6U2qU1le::Cqq3_aa33r_LNP},
        {"Cqq3_a33ar_LNP", &NPSMEFTd6U2qU1le::Cqq3_a33ar_LNP},
        {"Cqq3_3333r_LNP", &NPSMEFTd6U2qU1le::Cqq3_3333r_LNP},
        {"Cuu_aabbr_LNP", &NPSMEFTd6U2qU1le::Cuu_aabbr_LNP},
        {"Cuu_abbar_LNP", &NPSMEFTd6U2qU1le::Cuu_abbar_LNP},
        {"Cuu_aa33r_LNP", &NPSMEFTd6U2qU1le::Cuu_aa33r_LNP},
        {"Cuu_a33ar_LNP", &NPSMEFTd6U2qU1le::Cuu_a33ar_LNP},
        {"Cuu_3333r_LNP", &NPSMEFTd6U2qU1le::Cuu_3333r_LNP},
        {"Cdd_aabbr_LNP", &NPSMEFTd6U2qU1le::Cdd_aabbr_LNP},
        {"Cdd_abbar_LNP", &NPSMEFTd6U2qU1le::Cdd_abbar_LNP},
        {"Cdd_aa33r_LNP", &NPSMEFTd6U2qU1le::Cdd_aa33r_LNP},
        {"Cdd_a33ar_LNP", &NPSMEFTd6U2qU1le::Cdd_a33ar_LNP},
        {"Cdd_3333r_LNP", &NPSMEFTd6U2qU1le::Cdd_3333r_LNP},
        {"Cud1_aabbr_LNP", &NPSMEFTd6U2qU1le::Cud1_aabbr_LNP},
        {"Cud1_aa33r_LNP", &NPSMEFTd6U2qU1le::Cud1_aa33r_LNP},
        {"Cud1_33aar_LNP", &NPSMEFTd6U2qU1le::Cud1_33aar_LNP},
        {"Cud1_3333r_LNP", &NPSMEFTd6U2qU1le::Cud1_3333r_LNP},
        {"Cud8_aabbr_LNP", &NPSMEFTd6U2qU1le::Cud8_aabbr_LNP},
        {"Cud8_aa33r_LNP", &NPSMEFTd6U2qU1le::Cud8_aa33r_LNP},
        {"Cud8_33aar_LNP", &NPSMEFTd6U2qU1le::Cud8_33aar_LNP},
        {"Cud8_3333r_LNP", &NPSMEFTd6U2qU1le::Cud8_3333r_LNP},
        {"Cqu1_aabbr_LNP", &NPSMEFTd6U2qU1le::Cqu1_aabbr_LNP},
        {"Cqu1_aa33r_LNP", &NPSMEFTd6U2qU1le::Cqu1_aa33r_LNP},
        {"Cqu1_33aar_LNP", &NPSMEFTd6U2qU1le::Cqu1_33aar_LNP},
        {"Cqu1_3333r_LNP", &NPSMEFTd6U2qU1le::Cqu1_3333r_LNP},
        {"Cqu8_aabbr_LNP", &NPSMEFTd6U2qU1le::Cqu8_aabbr_LNP},
        {"Cqu8_aa33r_LNP", &NPSMEFTd6U2qU1le::Cqu8_aa33r_LNP},
        {"Cqu8_33aar_LNP", &NPSMEFTd6U2qU1le::Cqu8_33aar_LNP},
        {"Cqu8_3333r_LNP", &NPSMEFTd6U2qU1le::Cqu8_3333r_LNP},
        {"Cqd1_aabbr_LNP", &NPSMEFTd6U2qU1le::Cqd1_aabbr_LNP},
        {"Cqd1_aa33r_LNP", &NPSMEFTd6U2qU1le::Cqd1_aa33r_LNP},
        {"Cqd1_33aar_LNP", &NPSMEFTd6U2qU1le::Cqd1_33aar_LNP},
        {"Cqd1_3333r_LNP", &NPSMEFTd6U2qU1le::Cqd1_3333r_LNP},
        {"Cqd8_aabbr_LNP", &NPSMEFTd6U2qU1le::Cqd8_aabbr_LNP},
        {"Cqd8_aa33r_LNP", &NPSMEFTd6U2qU1le::Cqd8_aa33r_LNP},
        {"Cqd8_33aar_LNP", &NPSMEFTd6U2qU1le::Cqd8_33aar_LNP},
        {"Cqd8_3333r_LNP", &NPSMEFTd6U2qU1le::Cqd8_3333r_LNP},
        {"Cquqd1_3333r_LNP", &NPSMEFTd6U2qU1le::Cquqd1_3333r_LNP},
        {"Cquqd8_3333r_LNP", &NPSMEFTd6U2qU1le::Cquqd8_3333r_LNP},
        {"Clequ1_1133r_LNP", &NPSMEFTd6U2qU1le::Clequ1_1133r_LNP},
        {"Clequ1_2233r_LNP", &NPSMEFTd6U2qU1le::Clequ1_2233r_LNP},
        {"Clequ1_3333r_LNP", &NPSMEFTd6U2qU1le::Clequ1_3333r_LNP},
        {"Clequ3_1133r_LNP", &NPSMEFTd6U2qU1le::Clequ3_1133r_LNP},
        {"Clequ3_2233r_LNP", &NPSMEFTd6U2qU1le::Clequ3_2233r_LNP},
        {"Clequ3_3333r_LNP", &NPSMEFTd6U2qU1le::Clequ3_3333r_LNP},
        {"Lambda_NP", &NPSMEFTd6U2qU1le::Lambda_NP},
    };

    const std::unordered_map<std::string, double NPSMEFTd6U2qU1le::*>::const_iterator it = members.find(name);
    if (it != members.end())
        this->*(it->second) = value;
    else
        NPSMEFTd6General::setParameter(name, value);
}


void NPSMEFTd6U2qU1le::setNPSMEFTd6GeneralParameters()
{
    //The names of some WC are the same in both classes, we could try to define again only those whose name do not coincide
    //with the one of the General class. However, I think it's clearer to define again all the WC which are relevant for the
    //model with the new symmetry. Since we redefine them we use the scope resolution operator to set the values of the WC in
    //the General class
    
    //CHl1_11r_LNP = CHl1_11r_LNP;
    //CHl1_22r_LNP = CHl1_22r_LNP;
    
    //CHl3_11r_LNP = CHl3_11r_LNP;
    //CHl3_22r_LNP = CHl3_22r_LNP;
    
    //CHe_11r_LNP = CHe_11r_LNP;
    //CHe_22r_LNP = CHe_22r_LNP;
    
    CHq1_11r_LNP = CHq1_aar_LNP;
    CHq1_22r_LNP = CHq1_aar_LNP;
    
    CHq3_11r_LNP = CHq3_aar_LNP;
    CHq3_22r_LNP = CHq3_aar_LNP;
    
    CHu_11r_LNP = CHu_aar_LNP;
    CHu_22r_LNP = CHu_aar_LNP;
    
    CHd_11r_LNP = CHd_aar_LNP;
    CHd_22r_LNP = CHd_aar_LNP;
    
    //Cll_1111r_LNP = Cll_1111r_LNP;
    //Cll_1122r_LNP = Cll_1122r_LNP;
    //Cll_1221r_LNP = Cll_1221r_LNP;
    //Cll_1133r_LNP = Cll_1133r_LNP;
    //Cll_1331r_LNP = Cll_1331r_LNP;
    
    //Cll_2222r_LNP = Cll_2222r_LNP;    
    //Cll_2233r_LNP = Cll_2233r_LNP;        
    //Cll_2332r_LNP = Cll_2332r_LNP;
    
    Clq1_1111r_LNP = Clq1_11aar_LNP;
    Clq1_1122r_LNP = Clq1_11aar_LNP;
    Clq1_2211r_LNP = Clq1_22aar_LNP;
    Clq1_2222r_LNP = Clq1_22aar_LNP;
    
    //Clq1_1133r_LNP = Clq1_1133r_LNP;
    //Clq1_2233r_LNP = Clq1_2233r_LNP;
    
    Clq1_3311r_LNP = Clq1_33aar_LNP;
    Clq1_3322r_LNP = Clq1_33aar_LNP;
    
    Clq3_1111r_LNP = Clq3_11aar_LNP;
    Clq3_1122r_LNP = Clq3_11aar_LNP;
    Clq3_2211r_LNP = Clq3_22aar_LNP;
    Clq3_2222r_LNP = Clq3_22aar_LNP;
    
    //Clq3_1133r_LNP = Clq3_1133r_LNP;
    //Clq3_2233r_LNP = Clq3_2233r_LNP;
    
    Clq3_3311r_LNP = Clq3_33aar_LNP;
    Clq3_3322r_LNP = Clq3_33aar_LNP;
    
    //Cee_1111r_LNP = Cee_1111r_LNP;
    //Cee_1122r_LNP = Cee_1122r_LNP;
    //Cee_1133r_LNP = Cee_1133r_LNP;

    //Cee_2222r_LNP = Cee_2222r_LNP;    
    //Cee_2233r_LNP = Cee_2233r_LNP;
    
    Ceu_1111r_LNP = Ceu_11aar_LNP;
    Ceu_1122r_LNP = Ceu_11aar_LNP;
    
    Ceu_2211r_LNP = Ceu_22aar_LNP;
    Ceu_2222r_LNP = Ceu_22aar_LNP;
    
    //Ceu_1133r_LNP = Ceu_1133r_LNP;
    //Ceu_2233r_LNP = Ceu_2233r_LNP;
    
    Ceu_3311r_LNP = Ceu_33aar_LNP;
    Ceu_3322r_LNP = Ceu_33aar_LNP;
    
    Ced_1111r_LNP = Ced_11aar_LNP;
    Ced_1122r_LNP = Ced_11aar_LNP;
    
    Ced_2211r_LNP = Ced_22aar_LNP;
    Ced_2222r_LNP = Ced_22aar_LNP;
    
    //Ced_1133r_LNP = Ced_1133r_LNP;
    //Ced_2233r_LNP = Ced_2233r_LNP;
    
    Ced_3311r_LNP = Ced_33aar_LNP;
    Ced_3322r_LNP = Ced_33aar_LNP;
    
    //Cle_1111r_LNP = Cle_1111r_LNP;
    //Cle_1122r_LNP = Cle_1122r_LNP;
    //Cle_1133r_LNP = Cle_1133r_LNP;
    
    //Cle_2211r_LNP = Cle_2211r_LNP;
    //Cle_2222r_LNP = Cle_2222r_LNP;
    
    //Cle_2233r_LNP = Cle_2233r_LNP;
    
    //Cle_3311r_LNP = Cle_3311r_LNP;
    //Cle_3322r_LNP = Cle_3322r_LNP;
    
    Clu_1111r_LNP = Clu_11aar_LNP;
    Clu_1122r_LNP = Clu_11aar_LNP;
    
    Clu_2211r_LNP = Clu_22aar_LNP;
    Clu_2222r_LNP = Clu_22aar_LNP;
    
    //Clu_1133r_LNP = Clu_1133r_LNP;
    //Clu_2233r_LNP = Clu_2233r_LNP;
    
    Clu_3311r_LNP = Clu_33aar_LNP;
    Clu_3322r_LNP = Clu_33aar_LNP;
    
    Cld_1111r_LNP = Cld_11aar_LNP;
    Cld_1122r_LNP = Cld_11aar_LNP;
    
    Cld_2211r_LNP = Cld_22aar_LNP;
    Cld_2222r_LNP = Cld_22aar_LNP;
    
    //Cld_1133r_LNP = Cld_1133r_LNP;
    //Cld_2233r_LNP = Cld_2233r_LNP;
    
    Cld_3311r_LNP = Cld_33aar_LNP;
    Cld_3322r_LNP = Cld_33aar_LNP;
    
    Cqe_1111r_LNP = Cqe_aa11r_LNP;
    Cqe_1122r_LNP = Cqe_aa22r_LNP;
    
    Cqe_2211r_LNP = Cqe_aa11r_LNP;
    Cqe_2222r_LNP = Cqe_aa22r_LNP;
    
    Cqe_1133r_LNP = Cqe_aa33r_LNP;
    Cqe_2233r_LNP = Cqe_aa33r_LNP;
    
    //Cqe_3311r_LNP = Cqe_3311r_LNP;
    //Cqe_3322r_LNP = Cqe_3322r_LNP;
    
    Cqq1_1111r_LNP = Cqq1_aabbr_LNP + Cqq1_abbar_LNP;
    Cqq1_2222r_LNP = Cqq1_aabbr_LNP + Cqq1_abbar_LNP;
    
    Cqq1_1122r_LNP = Cqq1_aabbr_LNP;
    
    Cqq1_1133r_LNP = Cqq1_aa33r_LNP;
    Cqq1_2233r_LNP = Cqq1_aa33r_LNP;
    Cqq1_1221r_LNP = Cqq1_abbar_LNP;
    
    Cqq1_1331r_LNP = Cqq1_a33ar_LNP;
    Cqq1_2332r_LNP = Cqq1_a33ar_LNP;
     
    Cqq3_1111r_LNP = Cqq3_aabbr_LNP + Cqq3_abbar_LNP;
    Cqq3_2222r_LNP = Cqq3_aabbr_LNP + Cqq3_abbar_LNP;
    
    Cqq3_1122r_LNP = Cqq3_aabbr_LNP;
    
    Cqq3_1133r_LNP = Cqq3_aa33r_LNP;
    Cqq3_2233r_LNP = Cqq3_aa33r_LNP;

    Cqq3_1221r_LNP = Cqq3_abbar_LNP;
    
    Cqq3_1331r_LNP = Cqq3_a33ar_LNP;
    Cqq3_2332r_LNP = Cqq3_a33ar_LNP;
   
    Cuu_1111r_LNP = Cuu_aabbr_LNP + Cuu_abbar_LNP;
    Cuu_2222r_LNP = Cuu_aabbr_LNP + Cuu_abbar_LNP;
    
    Cuu_1122r_LNP = Cuu_aabbr_LNP;
    
    Cuu_1133r_LNP = Cuu_aa33r_LNP;
    Cuu_2233r_LNP = Cuu_aa33r_LNP;

    Cuu_1221r_LNP = Cuu_abbar_LNP;
    
    Cuu_1331r_LNP = Cuu_a33ar_LNP;
    Cuu_2332r_LNP = Cuu_a33ar_LNP;   
    
    Cdd_1111r_LNP = Cdd_aabbr_LNP + Cdd_abbar_LNP;
    Cdd_2222r_LNP = Cdd_aabbr_LNP + Cdd_abbar_LNP;
    
    Cdd_1122r_LNP = Cdd_aabbr_LNP;
    
    Cdd_1133r_LNP = Cdd_aa33r_LNP;
    Cdd_2233r_LNP = Cdd_aa33r_LNP;

    Cdd_1221r_LNP = Cdd_abbar_LNP;
    
    Cdd_1331r_LNP = Cdd_a33ar_LNP;
    Cdd_2332r_LNP = Cdd_a33ar_LNP;    
    
    Cud1_1111r_LNP = Cud1_aabbr_LNP;
    Cud1_1122r_LNP = Cud1_aabbr_LNP;
    
    Cud1_2211r_LNP = Cud1_aabbr_LNP;
    Cud1_2222r_LNP = Cud1_aabbr_LNP;
    
    Cud1_1133r_LNP = Cud1_aa33r_LNP;
    Cud1_2233r_LNP = Cud1_aa33r_LNP;
    
    Cud1_3311r_LNP = Cud1_33aar_LNP;
    Cud1_3322r_LNP = Cud1_33aar_LNP;
    
    Cud8_1111r_LNP = Cud8_aabbr_LNP;
    Cud8_1122r_LNP = Cud8_aabbr_LNP;
    
    Cud8_2211r_LNP = Cud8_aabbr_LNP;
    Cud8_2222r_LNP = Cud8_aabbr_LNP;
    
    Cud8_1133r_LNP = Cud8_aa33r_LNP;
    Cud8_2233r_LNP = Cud8_aa33r_LNP;
    
    Cud8_3311r_LNP = Cud8_33aar_LNP;
    Cud8_3322r_LNP = Cud8_33aar_LNP;
    
    Cqu1_1111r_LNP = Cqu1_aabbr_LNP;
    Cqu1_1122r_LNP = Cqu1_aabbr_LNP;
    
    Cqu1_2211r_LNP = Cqu1_aabbr_LNP;
    Cqu1_2222r_LNP = Cqu1_aabbr_LNP;
    
    Cqu1_1133r_LNP = Cqu1_aa33r_LNP;
    Cqu1_2233r_LNP = Cqu1_aa33r_LNP;
    
    Cqu1_3311r_LNP = Cqu1_33aar_LNP;
    Cqu1_3322r_LNP = Cqu1_33aar_LNP;
    
    Cqu8_1111r_LNP = Cqu8_aabbr_LNP;
    Cqu8_1122r_LNP = Cqu8_aabbr_LNP;
    
    Cqu8_2211r_LNP = Cqu8_aabbr_LNP;
    Cqu8_2222r_LNP = Cqu8_aabbr_LNP;
    
    Cqu8_1133r_LNP = Cqu8_aa33r_LNP;
    Cqu8_2233r_LNP = Cqu8_aa33r_LNP;
    
    Cqu8_3311r_LNP = Cqu8_33aar_LNP;
    Cqu8_3322r_LNP = Cqu8_33aar_LNP;
    
    Cqd1_1111r_LNP = Cqd1_aabbr_LNP;
    Cqd1_1122r_LNP = Cqd1_aabbr_LNP;
    
    Cqd1_2211r_LNP = Cqd1_aabbr_LNP;
    Cqd1_2222r_LNP = Cqd1_aabbr_LNP;
    
    Cqd1_1133r_LNP = Cqd1_aa33r_LNP;
    Cqd1_2233r_LNP = Cqd1_aa33r_LNP;
    
    Cqd1_3311r_LNP = Cqd1_33aar_LNP;
    Cqd1_3322r_LNP = Cqd1_33aar_LNP;
    
    Cqd8_1111r_LNP = Cqd8_aabbr_LNP;
    Cqd8_1122r_LNP = Cqd8_aabbr_LNP;
    
    Cqd8_2211r_LNP = Cqd8_aabbr_LNP;
    Cqd8_2222r_LNP = Cqd8_aabbr_LNP;
    
    Cqd8_1133r_LNP = Cqd8_aa33r_LNP;
    Cqd8_2233r_LNP = Cqd8_aa33r_LNP;
    
    Cqd8_3311r_LNP = Cqd8_33aar_LNP;
    Cqd8_3322r_LNP = Cqd8_33aar_LNP;    
    
}



bool NPSMEFTd6U2qU1le::PostUpdate()
{
    GenerateSMInitialConditions();
    
    setNPSMEFTd6GeneralParameters();
    
    if (!NPSMEFTd6General::PostUpdate()) return (false);
    
    return (true);
        
}
