function [pre_S2_PSR_w_smallMcorr,pre_S2_PSR,pre_S2_PSR_W_add_Sigma_al,pre_S2_PSR_W_minus_Sigma_al,pre_fault_based_Asp,pre_fault_based_Wrup,W_add_Sigma_al,W_minus_Sigma_al,pre_fault_based_A,RWR_used,NZbor_regional_mean_SSM_used,M1,M2]=sub_makeComparecurve(Lon,Lat,Mw,dip,ZBSZ,Rake_used);
%                                     by Bob J.Y. Huang in December 2026
%%%% check regional from Hypolon & Hypolat
minLON_CA=-125;maxLON_CA=-112;minLAT_CA=31;maxLAT_CA=42; % California
minLON_TW=119;maxLON_TW=123;minLAT_TW=21.5;maxLAT_TW=25.5; % Taiwan
minLON_JP=128.88;maxLON_JP=145;minLAT_JP=29.79;maxLAT_JP=46; % Japan
minLON_NZ=162;maxLON_NZ=180;minLAT_NZ=-48;maxLAT_NZ=-33; % New Zealand
minLON_TR=26;maxLON_TR=47;minLAT_TR=34;maxLAT_TR=46; % Turkiye
minLON_IR=47;maxLON_IR=64.5;minLAT_IR=24.36;maxLAT_IR=42.83; % Iran
minLON_NWCN=80;maxLON_NWCN=112;minLAT_NWCN=32;maxLAT_NWCN=55; % NorthWest China
minLON_AF=64.5;maxLON_AF=80;minLAT_AF=29.2;maxLAT_AF=46; % Afghanistan
minLON_SEU=10;maxLON_SEU=26;minLAT_SEU=33;maxLAT_SEU=46; % South Europe SEU (combined Greece and Italy)
minLON_SHI=71.26;maxLON_SHI=92;minLAT_SHI=24.36;maxLAT_SHI=37.5; %South Himalayas region
minLON_SA=92;maxLON_SA=109.29;minLAT_SA=17;maxLAT_SA=32; % South Asia
region_nm_forsort=[{'SHI'},{'CA'},{'TW'},{'JP'},{'NZ'},{'TR'},{'IR'},{'NWCN'},{'AF'},{'SEU'},{'SA'}];
gotRegionYN=0;
for j=1:length(region_nm_forsort)
  eval(['minLON_forcheck=minLON_',region_nm_forsort{j},';']);
  eval(['maxLON_forcheck=maxLON_',region_nm_forsort{j},';']);
  eval(['minLAT_forcheck=minLAT_',region_nm_forsort{j},';']);
  eval(['maxLAT_forcheck=maxLAT_',region_nm_forsort{j},';']);
  if(Lon>=minLON_forcheck&Lon<=maxLON_forcheck&Lat>=minLAT_forcheck&Lat<=maxLAT_forcheck)
    eval(['Region_assign=''',region_nm_forsort{j},''';']);
    gotRegionYN=1;
    break
  end
end
if(gotRegionYN==0)
  Region_assign='others'; % means global regions
end
if(strcmp(Region_assign,'CA')==1)
  NZbor_regional_mean_SSM_used=0.74; % mean regional NZbor from Table1 in Huang et al. (2024); CA region
elseif(strcmp(Region_assign,'SHI')==1)
  NZbor_regional_mean_SSM_used=0.66; % mean regional NZbor from Table1 in Huang et al. (2024); global mean 
elseif(strcmp(Region_assign,'TW')==1)
  NZbor_regional_mean_SSM_used=0.71; % mean regional NZbor from Table1 in Huang et al. (2024); TW region
elseif(strcmp(Region_assign,'JP')==1)
  NZbor_regional_mean_SSM_used=0.70; % mean regional NZbor from Table1 in Huang et al. (2024); JP region
elseif(strcmp(Region_assign,'NZ')==1)
  NZbor_regional_mean_SSM_used=0.66; % mean regional NZbor from Table1 in Huang et al. (2024); global mean
elseif(strcmp(Region_assign,'TR')==1)
  NZbor_regional_mean_SSM_used=0.66; % mean regional NZbor from Table1 in Huang et al. (2024); global mean
elseif(strcmp(Region_assign,'IR')==1)
  NZbor_regional_mean_SSM_used=0.66; % mean regional NZbor from Table1 in Huang et al. (2024); global mean
elseif(strcmp(Region_assign,'NWCN')==1)
  NZbor_regional_mean_SSM_used=0.66; % mean regional NZbor from Table1 in Huang et al. (2024); global mean
elseif(strcmp(Region_assign,'AF')==1)
  NZbor_regional_mean_SSM_used=0.66; % mean regional NZbor from Table1 in Huang et al. (2024); global mean
elseif(strcmp(Region_assign,'SEU')==1)
  NZbor_regional_mean_SSM_used=0.66; % mean regional NZbor from Table1 in Huang et al. (2024); global mean
elseif(strcmp(Region_assign,'SA')==1)
  NZbor_regional_mean_SSM_used=0.66; % mean regional NZbor from Table1 in Huang et al. (2024); global mean
elseif(strcmp(Region_assign,'others')==1)
  NZbor_regional_mean_SSM_used=0.66; % mean regional NZbor from Table1 in Huang et al. (2024); global mean
end
%%%%
%---- Use regional mean scaling (MS) NZbor directly, w/o free surface effect
%     Applied M1 instead of M_{BP}, which correlated with both fault-zone-specific W_{Flt} (FZS_WFlt) 
%       and the dip angle.
FZS_WFlt=ZBSZ/sind(dip); 
[pre_fault_based_Asp,pre_fault_based_A,pre_fault_based_Wrup,Mdep_sigma_Wrup,M1,M2]=sub_fault_based_Hea24(Mw,NZbor_regional_mean_SSM_used,FZS_WFlt);
RWR_used=pre_fault_based_Wrup./(FZS_WFlt);
if(RWR_used>1) RWR_used=1; end
%----
[pre_S2_PSR,y_lo_PSR,y_high_PSR]=sub_RWR_derived_PSRmodel(RWR_used,Rake_used);
%--- Add a small M correction for alpha to acknowledge that the extrapolated part of M<6 should correspond to a lower hypo ratio, which drives the PSR down.
[pre_S2_PSR_w_smallMcorr]=sub_RWR_derived_PSRmodel_addsmallMcorr(RWR_used,Mw,Rake_used);
% considering 2 times of aleatory variability (5% to 95% confidence interval) of Wrup
W_add_Sigma_al=10.^(log10(pre_fault_based_Wrup)+2*Mdep_sigma_Wrup);
RWR_used_add_Sigma_al=W_add_Sigma_al./(FZS_WFlt);
if(RWR_used_add_Sigma_al>1) RWR_used_add_Sigma_al=1; end
if(W_add_Sigma_al>10.^(log10(FZS_WFlt)+2*0.02))
  W_add_Sigma_al=10.^(log10(FZS_WFlt)+2*0.02);
end
[pre_S2_PSR_W_add_Sigma_al,y_lo_PSR_W_add_Sigma_al,y_high_PSR_W_add_Sigma_al]=sub_RWR_derived_PSRmodel(RWR_used_add_Sigma_al,Rake_used);
W_minus_Sigma_al=10.^(log10(pre_fault_based_Wrup)-2*Mdep_sigma_Wrup);
RWR_used_minus_Sigma_al=W_minus_Sigma_al./(FZS_WFlt);
if(RWR_used_minus_Sigma_al>1) RWR_used_minus_Sigma_al=1; end
[pre_S2_PSR_W_minus_Sigma_al,y_lo_PSR_W_minus_Sigma_al,y_high_PSR_W_minus_Sigma_al]=sub_RWR_derived_PSRmodel(RWR_used_minus_Sigma_al,Rake_used);
