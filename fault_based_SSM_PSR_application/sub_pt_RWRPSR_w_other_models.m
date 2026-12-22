function [nu]=sub_pt_RWRPSR_w_other_models(pre_S2_PSR_w_smallMcorr1,pre_S2_PSR_w_smallMcorr2,pre_S2_PSR_w_smallMcorr3,PSR_RWR_M1,PSR_RWR_M2,PSR_RWR_M3,Mea25_P1,Mea25_P2,Mea25_P3,Mea25_M1,Mea25_M2,Mea25_M3,outnm,Comp_SoF);
%                                     by Bob J.Y. Huang in December 2026
nu='';
%---- generate PSR from Pizza et al. (2023) with different fault type
example_M_Pea23=5.5:0.1:7.9;
example_M_Pea23_SS=5.5:0.1:7.8;example_M_Pea23_RV=5.5:0.1:7.9;example_M_Pea23_NML=5.5:0.1:7.1; % in their table 2
c0_ALL_M_Pea23=-14.47;c1_ALL_M_Pea23=2.177; % from Pizza et al. 2023 Tab 2 all type
pre_ztmp_model_Mw_Pea23_ALL=c0_ALL_M_Pea23+(example_M_Pea23.*c1_ALL_M_Pea23);
logitfit_model_Mw_Pea23_ALL=(exp(pre_ztmp_model_Mw_Pea23_ALL))./(1+(exp(pre_ztmp_model_Mw_Pea23_ALL)));
c0_NML_M_Pea23=-13.5;c1_NML_M_Pea23=2.159; % NML
pre_ztmp_model_Mw_Pea23_NML=c0_NML_M_Pea23+(example_M_Pea23_NML.*c1_NML_M_Pea23);
logitfit_model_Mw_Pea23_NML=(exp(pre_ztmp_model_Mw_Pea23_NML))./(1+(exp(pre_ztmp_model_Mw_Pea23_NML)));
c0_RV_M_Pea23=-10.75;c1_RV_M_Pea23=1.427; % RV
pre_ztmp_model_Mw_Pea23_RV=c0_RV_M_Pea23+(example_M_Pea23_RV.*c1_RV_M_Pea23);
logitfit_model_Mw_Pea23_RV=(exp(pre_ztmp_model_Mw_Pea23_RV))./(1+(exp(pre_ztmp_model_Mw_Pea23_RV)));
c0_SS_M_Pea23=-28.56;c1_SS_M_Pea23=4.436; % SS
pre_ztmp_model_Mw_Pea23_SS=c0_SS_M_Pea23+(example_M_Pea23_SS.*c1_SS_M_Pea23);
logitfit_model_Mw_Pea23_SS=(exp(pre_ztmp_model_Mw_Pea23_SS))./(1+(exp(pre_ztmp_model_Mw_Pea23_SS)));
example_M_extrapolate_Pea23=4.7:0.1:8.0;
pre_ztmp_model_Mw_extrapolate_Pea23_NML=c0_NML_M_Pea23+(example_M_extrapolate_Pea23.*c1_NML_M_Pea23);
logitfit_model_Mw_extrapolate_Pea23_NML=(exp(pre_ztmp_model_Mw_extrapolate_Pea23_NML))./(1+(exp(pre_ztmp_model_Mw_extrapolate_Pea23_NML)));
pre_ztmp_model_Mw_extrapolate_Pea23_RV=c0_RV_M_Pea23+(example_M_extrapolate_Pea23.*c1_RV_M_Pea23);
logitfit_model_Mw_extrapolate_Pea23_RV=(exp(pre_ztmp_model_Mw_extrapolate_Pea23_RV))./(1+(exp(pre_ztmp_model_Mw_extrapolate_Pea23_RV)));
pre_ztmp_model_Mw_extrapolate_Pea23_SS=c0_SS_M_Pea23+(example_M_extrapolate_Pea23.*c1_SS_M_Pea23);
logitfit_model_Mw_extrapolate_Pea23_SS=(exp(pre_ztmp_model_Mw_extrapolate_Pea23_SS))./(1+(exp(pre_ztmp_model_Mw_extrapolate_Pea23_SS)));
%---- generate PSR from Youngs et al. (2003) all types
example_M_Yea03=4.7:0.01:8.13;
c0_S1_M_Yea03=-12.51;c1_S1_M_Yea03=2.053; % description of Tab 1 in Pizza et al. 2023; dataset from Wells and Coppersmith 1993
pre_ztmp_model_Mw_Yea03=c0_S1_M_Yea03+(example_M_Yea03.*c1_S1_M_Yea03);
logitfit_model_Mw_Yea03=(exp(pre_ztmp_model_Mw_Yea03))./(1+(exp(pre_ztmp_model_Mw_Yea03)));
%---- generate PSR from Moss and Ross (2011) RV types
example_M_MR11=5.5:0.1:8;
c0_S1_M_MR11=7.3;c1_S1_M_MR11=-1.03; % description of Eq. (5) of Moss and Ross (2011)
pre_ztmp_model_Mw_MR11=c0_S1_M_MR11+(example_M_MR11.*c1_S1_M_MR11);
logitfit_model_Mw_MR11=(1./(1+(exp(pre_ztmp_model_Mw_MR11))));
example_M_extrapolate_MR11=4.7:0.1:8;
pre_ztmp_model_Mw_extrapolate_MR11=c0_S1_M_MR11+(example_M_extrapolate_MR11.*c1_S1_M_MR11);
logitfit_model_Mw_extrapolate_MR11=(1./(1+(exp(pre_ztmp_model_Mw_extrapolate_MR11))));
%---- 
if(strcmp(Comp_SoF,'SS')==1)
  Comp_P1=logitfit_model_Mw_Pea23_SS;Comp_M1=example_M_Pea23_SS;
  Comp_P1_extrapolate=logitfit_model_Mw_extrapolate_Pea23_SS;Comp_M1_extrapolate=example_M_extrapolate_Pea23;
  Comp_P2=logitfit_model_Mw_Yea03;Comp_M2=example_M_Yea03;
  Leg_Comp1='Pea23, SS';
elseif(strcmp(Comp_SoF,'RV')==1)
  Comp_P1=logitfit_model_Mw_Pea23_RV;Comp_M1=example_M_Pea23_RV;
  Comp_P1_extrapolate=logitfit_model_Mw_extrapolate_Pea23_RV;Comp_M1_extrapolate=example_M_extrapolate_Pea23;
  Comp_P2=logitfit_model_Mw_Yea03;Comp_M2=example_M_Yea03;
  Comp_P3=logitfit_model_Mw_MR11;Comp_M3=example_M_MR11;
  Comp_P3_extrapolate=logitfit_model_Mw_extrapolate_MR11;Comp_M3_extrapolate=example_M_extrapolate_MR11;
  Leg_Comp1='Pea23, RV';
  Leg_Comp3='MR11, RV';
elseif(strcmp(Comp_SoF,'NML')==1)
  Comp_P1=logitfit_model_Mw_Pea23_NML;Comp_M1=example_M_Pea23_NML;
  Comp_P1_extrapolate=logitfit_model_Mw_extrapolate_Pea23_NML;Comp_M1_extrapolate=example_M_extrapolate_Pea23;
  Comp_P2=logitfit_model_Mw_Yea03;Comp_M2=example_M_Yea03;
  Leg_Comp1='Pea23, NML';
end  
%%% evaluate regions
index_dash=find(outnm=='_');
region=outnm(index_dash(1)+1:index_dash(2)-1);
Comptype=outnm(index_dash(2)+1:index_dash(3)-1);
%%%
%---- Find M=6 location
index_M60=find(abs(PSR_RWR_M1-6)==min(abs(PSR_RWR_M1-6)));
%----
figure(1);
  H1=axes('position',[0.15,0.09,0.33,0.39]);
%-- plot for legend
  Msize=5.5;  
  plot(PSR_RWR_M1,log10(pre_S2_PSR_w_smallMcorr1),'-r','linewidth',1,'markersize',Msize);hold on;
  plot(Mea25_M1,log10(Mea25_P1),'-','color',[255/255 142/255 85/255],'linewidth',1,'markersize',Msize);
  if(strcmp(Comp_SoF,'RV')==1)
    plot(Comp_M1_extrapolate,log10(Comp_P1_extrapolate),'linestyle','--','color','g','linewidth',1.5);
    plot(Comp_M1,log10(Comp_P1),'linestyle','-','color','g','linewidth',1.5);
    plot(Comp_M3,log10(Comp_P3),'linestyle','-','color',[0.7,0.7,0.7],'linewidth',1.5);
    plot(Comp_M3_extrapolate,log10(Comp_P3_extrapolate),'linestyle','--','color',[0.7,0.7,0.7],'linewidth',1.5);
    LH=legend('This study with Hea24 W_R_u_p model','Mea25, AGG, SS',Leg_Comp1,Leg_Comp3,4);
  else
    plot(Comp_M1_extrapolate,log10(Comp_P1_extrapolate),'linestyle','--','color','g','linewidth',1.5);
    plot(Comp_M1,log10(Comp_P1),'linestyle','-','color','g','linewidth',1.5);
    LH=legend('This study with Hea24 W_R_u_p model','Mea25, AGG, SS',Leg_Comp1,4);
  end
  po=get(LH,'position');set(LH,'position',[po(1)+0.34,po(2)+0.42,po(3)*0.7,po(4)*0.7],'FontSize',12,'fontweight','bold');
  plot(Mea25_M1,log10(Mea25_P1),'-^','color',[255/255 142/255 85/255],'linewidth',1,'markersize',Msize);
  plot(Mea25_M2,log10(Mea25_P2),'-o','color',[255/255 142/255 85/255],'linewidth',1,'markersize',Msize);
  plot(Mea25_M3,log10(Mea25_P3),'-s','color',[255/255 142/255 85/255],'linewidth',1,'markersize',Msize);
  plot(PSR_RWR_M1,log10(pre_S2_PSR_w_smallMcorr1),'-^r','linewidth',1,'markersize',Msize);
  plot(PSR_RWR_M2,log10(pre_S2_PSR_w_smallMcorr2),'-or','linewidth',1,'markersize',Msize);
  plot(PSR_RWR_M3,log10(pre_S2_PSR_w_smallMcorr3),'-sr','linewidth',1,'markersize',Msize);
  if(strcmp(Comp_SoF,'RV')==1)
    plot(Comp_M1_extrapolate,log10(Comp_P1_extrapolate),'linestyle','--','color','g','linewidth',1);
    plot(Comp_M1,log10(Comp_P1),'linestyle','-','color','g','linewidth',1);
    plot(Comp_M3,log10(Comp_P3),'linestyle','-','color',[0.7,0.7,0.7],'linewidth',1);
    plot(Comp_M3_extrapolate,log10(Comp_P3_extrapolate),'linestyle','--','color',[0.7,0.7,0.7],'linewidth',1);
  else
    plot(Comp_M1_extrapolate,log10(Comp_P1_extrapolate),'linestyle','--','color','g','linewidth',1);
    plot(Comp_M1,log10(Comp_P1),'linestyle','-','color','g','linewidth',1);
  end
%----
  grid on;
  xlabel('M','FontSize',16,'fontweight','bold');
  ylabel('PSR','FontSize',16,'fontweight','bold');
  xlim([4.8,8.2]);
  ylim([-3 0]);
H2=axes('position',[0.56,0.09,0.33,0.39]);
%--- for legend put in the left frame (because the left frame gives the global legend so I do it here)
  plot(Mea25_M1(1),Mea25_P1(1),'^k','linewidth',1,'markersize',Msize);hold on;
  plot(Mea25_M2(1),Mea25_P2(1),'ok','linewidth',1,'markersize',Msize);
  plot(Mea25_M3(1),Mea25_P3(1),'sk','linewidth',1,'markersize',Msize);
  LH=legend('W_F_l_t=5km','         15km','         25km',3);
  po=get(LH,'position');set(LH,'position',[po(1)-0.258,po(2)+0.003,po(3)*0.7,po(4)*0.7],'FontSize',10,'fontweight','bold');
%---
  plot(Mea25_M1,Mea25_P1,'-^','color',[255/255 142/255 85/255],'linewidth',1,'markersize',Msize);
  plot(Mea25_M2,Mea25_P2,'-o','color',[255/255 142/255 85/255],'linewidth',1,'markersize',Msize);
  plot(Mea25_M3,Mea25_P3,'-s','color',[255/255 142/255 85/255],'linewidth',1,'markersize',Msize);
  plot(PSR_RWR_M1,pre_S2_PSR_w_smallMcorr1,'-^r','linewidth',1,'markersize',Msize);
  plot(PSR_RWR_M2,pre_S2_PSR_w_smallMcorr2,'-or','linewidth',1,'markersize',Msize);
  plot(PSR_RWR_M3,pre_S2_PSR_w_smallMcorr3,'-sr','linewidth',1,'markersize',Msize);    
  if(strcmp(Comp_SoF,'RV')==1)
    plot(Comp_M1_extrapolate,Comp_P1_extrapolate,'linestyle','--','color','g','linewidth',1.5);
    plot(Comp_M1,Comp_P1,'linestyle','-','color','g','linewidth',1.5);
    plot(Comp_M3_extrapolate,Comp_P3_extrapolate,'linestyle','--','color',[0.7,0.7,0.7],'linewidth',1.5);
    plot(Comp_M3,Comp_P3,'linestyle','-','color',[0.7,0.7,0.7],'linewidth',1.5);
  else
    plot(Comp_M1_extrapolate,Comp_P1_extrapolate,'linestyle','--','color','g','linewidth',1.5);
    plot(Comp_M1,Comp_P1,'linestyle','-','color','g','linewidth',1.5);
  end
%----
  grid on;
  xlabel('M','FontSize',16,'fontweight','bold');
  ylabel('PSR','FontSize',16,'fontweight','bold');
  xlim([4.8,8.2]);
  ylim([0 1]);
%-----
ytick_lin=[0.001:0.001:0.01,0.02:0.01:0.1,0.2:0.1:1];ytick_log=log10(ytick_lin);
set(H1,'position',[0.15,0.09,0.33,0.39],'fontsize',12,'fontweight','bold','xtick',[5:0.5:8],'ytick',ytick_log,'yticklabel',[{0.001},{''},{''},{''},{0.005},{''},{''},{''},{''},{0.01},{''},{''},{''},{0.05},{''},{''},{''},{''},{0.1},{''},{''},{''},{0.5},{''},{''},{''},{''},{1}]);
set(H2,'position',[0.56,0.09,0.33,0.39],'fontsize',12,'fontweight','bold','xtick',[5:0.5:8]);

print(gcf,outnm,'-deps2c');unix(['convert -density 200 ',outnm,'.eps ',outnm,'.png']);
close all;


