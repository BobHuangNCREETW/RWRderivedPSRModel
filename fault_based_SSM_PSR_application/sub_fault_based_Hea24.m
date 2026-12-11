function [pre_fault_based_Asp,pre_fault_based_A,pre_fault_based_Wrup,Mdep_sigma_Wrup,M1,M2]=sub_fault_based_Hea24(Mw,NZbor,FZS_WFlt)
%-----
%      This is the translated fault-based source scaling model (SSM) derived from the original 
%        regional-scale SSMs by Huang et al. (SRL, 2024), denoted as Hea24. The detailed translation 
%        process is described and presented in the electronic supplement of Huang and Abrahamson (in preparation, 2026).
%      Inputs for the SSM:
%      Mw:            Moment magnitude.
%      NZbor:         The normalized depth of the fault rupture bottom is 0.74 (CA), 0.71 (TW), 0.70 (JP), 
%                       and 0.66 (global), respectively.
%      FZS_WFlt:      The fault-zone-specific fault width (W_{Flt}).
%      Outputs:
%      pre_fault_based_Asp:  Mean prediction of the aspect ratio derived from the fault-based Hea24 SSM.
%      pre_fault_based_A:    Mean prediction of the area derived from the fault-based Hea24 SSM.
%      pre_fault_based_Wrup: Mean predicted rupture width (W_{Rup}) from the updated fault-based Hea24 SSM.
%      Mdep_sigma_Wrup:      The magnitude-dependent aleatory standard deviation (sigma_al) model for W_{Rup}
%      M1:                   The first magnitude break point is calculated as the W_Rup median before the 
%                              width-limit effect plus one aleatory standard deviation, equal to W_{Flt}.
%      M2:                   The second magnitude break point is calculated as the W_Rup median before the 
%                              width-limit effect, minus three times the aleatory standard deviation, equals W_{Flt}.
%                                     by Bob J.Y. Huang in December 2026
%%%%%%
sigma_Wrup_global=0.12; %This is the sigma in log10 units of the applied W_Rup model. For example, a 0.12 value for Hea24 (derived from Monte Carlo sampling of A and Asp using a multivariate log-normal distribution: sigma_Asp_global=0.1534; sigma_A_global=0.2411; rho=0.3379), which are from residuals between the earthquake data in Table 1 and Hea24 (observation) and the Hea24 model (S3_Asp and S3_A).
small_num_for_sigma=0.02;
slope_b_SSM=0.5; % from Hea24 WRup scaling model before width limit
%--- get M1, M2 
RWR_eq_plusoneSigma=round(10^((-1)*sigma_Wrup_global)*100)/100;
M1=2*(log10(FZS_WFlt*RWR_eq_plusoneSigma))-(0.509*NZbor)+4.26;
RWR_eq_minusthreeSigma=round(10^(3*sigma_Wrup_global)*100)/100;
M2=2*(log10(FZS_WFlt*RWR_eq_minusthreeSigma))-(0.509*NZbor)+4.26;
%--- set A before and after width-limit
if(Mw<=M1)
  pre_fault_based_A=10^(Mw-4.017+(0.313*NZbor));
elseif(Mw>M1)
  pre_fault_based_A=10^(Mw-4.24+(0.313*NZbor)+max(-0.215*(max(Mw,M1)-(M1+1.37))-0.068,-0.068));
end
%--- set W for all range
if(Mw<=M1)
  pre_fault_based_Wrup=10.^(slope_b_SSM*Mw-2.1283+0.2544*NZbor);
elseif(Mw>M1&Mw<=M2)
  pre_fault_based_Wrup=10.^((log10(FZS_WFlt)-sigma_Wrup_global)+(slope_b_SSM/4)*(Mw-M1));
elseif(Mw>M2)
  pre_fault_based_Wrup=10.^(log10(FZS_WFlt));
end
pre_fault_based_Asp=pre_fault_based_A/(pre_fault_based_Wrup^2); % fixed A and refined aspect ratio
%--- Set M dependent aleatory variability for Wrup
Sigma_taper=min(max(slope_b_SSM*(Mw-M1)/(4*sigma_Wrup_global),0),1);
Mdep_sigma_Wrup=sigma_Wrup_global-((sigma_Wrup_global-small_num_for_sigma)*Sigma_taper);
