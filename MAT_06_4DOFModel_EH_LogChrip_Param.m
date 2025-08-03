clc ;
clear ;

% Parameters ##############################################################

g=9.806 ;
mu0=4*pi*10^-7 ;

Lambda03=1:0.1:3.0 ;
Lambda04=1:0.1:3.0 ;

Sv1=zeros(length(Lambda03),length(Lambda04)) ;
Sv2=zeros(length(Lambda03),length(Lambda04)) ;

Maxv1=zeros(length(Lambda03),length(Lambda04)) ;
Maxv2=zeros(length(Lambda03),length(Lambda04)) ;

for ii=1:length(Lambda03) 

    disp(ii) ;

    for jj=1:length(Lambda04)  
        
%##########################################################################
% Base Excitation 
%##########################################################################

Aerror=0.0 ;
Ab=(0.25+Aerror)*g ;

dt=0.01 ;
t=0:dt:180 ; 
nt=length(t) ;

f0=4 ;
f1=54 ;
t1=t(nt) ;

AccEQ=Ab*chirp(t,f0,t1,f1,"logarithmic") ;
nAccEQ=length(AccEQ) ;

Beta=(f1/f0)^(1/t1) ;
fbt=f0*Beta.^t ;

ddub=[t' AccEQ'] ;

% #########################################################################
% Eletrical Domain Parameters 
% #########################################################################

% Magnets #################################################################

Br=1.32 ;   

dm1=0.250*0.0254 ;      
dm2=0.750*0.0254 ;  

tm=(dm2-dm1)/2 ;
dm=dm1 ;
hm=0.500*0.0254 ;   

% Coils ###################################################################

dw=0.00795*0.0254 ; 
Aw=pi*dw^2/4 ;

% Coli 1 ---------------------------------

dc11=1.000*0.0254 ;
dc12=1.485*0.0254 ;

tc1=(dc12-dc11)/2 ;
dc1=dc11 ;
hc1=0.485*0.0254 ;

Nh1=round(hc1/dw) ;
Nt1=round(tc1/dw) ;

dcavg1=(dc11+dc12)/2 ;
rcavg1=dcavg1/2 ;
lw1=2*pi*rcavg1*Nt1*Nh1 ;
rhoc=1.7*10^-8 ;
Rc1=rhoc*lw1/Aw ;

Rl1=0.0*Rc1 ; % Open Circuit

% Coil 2 ---------------------------------

dc21=1.000*0.0254 ;
dc22=1.465*0.0254 ;

tc2=(dc22-dc21)/2 ;
dc2=dc21 ;
hc2=0.465*0.0254 ;

Nh2=round(hc2/dw) ;
Nt2=round(tc2/dw) ;

dcavg2=(dc21+dc22)/2 ;
rcavg2=dcavg2/2 ;
lw2=2*pi*rcavg2*Nt2*Nh2 ;
rhoc=1.7*10^-8 ;
Rc2=rhoc*lw2/Aw ;

Rl2=0.0*Rc2 ; % Open Circuit

% #########################################################################
% Mechanical Domain Parameters
% #########################################################################

% Mass -------------------------------------------------------------------- 

Mm=28.8/1000 ;   % Magnet 1 mass (kg) 

Mt1=Mm*2 ;  % Tip mass 1 (kg)
Mt2=Mm*2 ;  % Tip mass 2 (kg)

Lambda3=Lambda03(ii) ; % a
Mt3=Mm*Lambda3 ;  % Tip mass 3 (kg) 

Lambda4=Lambda04(ii) ; % a
Mt4=Mm*Lambda4 ;  % Tip mass 4 (kg) 

% Stiffness --------------------------------------------------------------- 

E=2750*10^6;             

L1=(7.5-0.0)*0.0254 ; % Why 0.4?   
L2=(6.8-0.0)*0.0254 ;    
L3=(6.4-0.0)*0.0254 ;    
L4=(3.0-0.0)*0.0254 ; % Length of beam 4 (m) is variable! 

% Height and width values for the beams
H=(1/4)*0.0254 ;   

delta=(1/10)*0.0254;   % Slit width (m)

W10 = 3.0*0.0254 ;    
W20 = 2.2*0.0254 ;    
W30 = 1.4*0.0254 ;    
W40 = 0.6*0.0254 ;   

W1 = W10-W20-2*delta ;  
W2 = W20-W30-2*delta ;  
W3 = W30-W40-2*delta ;  
W4 = W40 ;  
 
V1=L1*W1*H ;
mass_density1=1250 ;
mL1=(mass_density1*V1/L1) ;

V2=L2*W2*H ;
mass_density2=1250 ;
mL2=(mass_density2*V2/L2) ;

V3=L3*W3*H ;
mass_density3=1250 ;
mL3=(mass_density3*V3/L3) ;

V4=L4*W4*H ;
mass_density4=1250 ;
mL4=(mass_density4*V4/L4) ;

% Moment of inertia calculations for the four bemas
I1 = (1/12) * H^3 * W1 ;  % Moment of inertia for beam 1
I2 = (1/12) * H^3 * W2 ;  % Moment of inertia for beam 2
I3 = (1/12) * H^3 * W3 ;  % Moment of inertia for beam 3
I4 = (1/12) * H^3 * W4 ;  % Moment of inertia for beam 4

% Define the flexural rigidities for each beam 
EI1 = E * I1; % Flexural rigidity of beam 1 (N.m^2)
EI2 = E * I2; % Flexural rigidity of beam 2 (N.m^2)
EI3 = E * I3; % Flexural rigidity of beam 3 (N.m^2)
EI4 = E * I4; % Flexural rigidity of beam 4 (N.m^2)

% Matrices ################################################################

% Mass --------------------------------------------------------------------

m1=Mt1+mL1*L1*33/140 ;
m2=Mt2+mL2*L2*33/140 ;

m3=Mt3+mL3*L3*33/140 ;
m4=Mt4+mL4*L4*33/140 ;

M_mat =[m1 0 0 0 ; 0 m2 0 0 ; 0 0 m3 0 ; 0 0 0 m4] ;

% Stiffness ---------------------------------------------------------------

a1=L1 ; 
a2=L1-L2 ;
a3=L1-L2+L3 ;
a4=L1-L2+L3-L4 ;

b2=L2 ;
b3=L2-L3 ;
b4=L2-L3+L4 ;

c3=L3 ;
c4=L3-L4 ;

d4=L4 ;

A11=(L1^3/EI1)*Afun(a1/L1,a1/L1) ;
A12=(L1^3/EI1)*Afun(a1/L1,a2/L1) ;
A13=(L1^3/EI1)*Afun(a1/L1,a3/L1) ;
A14=(L1^3/EI1)*Afun(a1/L1,a4/L1) ;

A21=(L1^3/EI1)*Afun(a2/L1,a1/L1) ;
A22=(L1^3/EI1)*Afun(a2/L1,a2/L1) + (L2^3/EI2)*Afun(b2/L2,b2/L2) ;
A23=(L1^3/EI1)*Afun(a2/L1,a3/L1) + (L2^3/EI2)*Afun(b2/L2,b3/L2) ;
A24=(L1^3/EI1)*Afun(a2/L1,a4/L1) + (L2^3/EI2)*Afun(b2/L2,b4/L2) ;

A31=(L1^3/EI1)*Afun(a3/L1,a1/L1) ;
A32=(L1^3/EI1)*Afun(a3/L1,a2/L1) + (L2^3/EI2)*Afun(b3/L2,b2/L2) ;
A33=(L1^3/EI1)*Afun(a3/L1,a3/L1) + (L2^3/EI2)*Afun(b3/L2,b3/L2) + (L3^3/EI3)*Afun(c3/L3,c3/L3) ;
A34=(L1^3/EI1)*Afun(a3/L1,a4/L1) + (L2^3/EI2)*Afun(b3/L2,b4/L2) + (L3^3/EI3)*Afun(c3/L3,c4/L3) ;

A41=(L1^3/EI1)*Afun(a4/L1,a1/L1) ;
A42=(L1^3/EI1)*Afun(a4/L1,a2/L1) + (L2^3/EI2)*Afun(b4/L2,b2/L2) ;
A43=(L1^3/EI1)*Afun(a4/L1,a3/L1) + (L2^3/EI2)*Afun(b4/L2,b3/L2) + (L3^3/EI3)*Afun(c4/L3,c3/L3) ;
A44=(L1^3/EI1)*Afun(a4/L1,a4/L1) + (L2^3/EI2)*Afun(b4/L2,b4/L2) + (L3^3/EI3)*Afun(c4/L3,c4/L3) + (L4^3/EI4)*Afun(d4/L4,d4/L4) ;

A=[A11 A12 A13 A14 ; A21 A22 A23 A24 ; A31 A32 A33 A34 ; A41 A42 A43 A44] ;
K_mat=inv(A) ;

% Natural Frequency -------------------------------------------------------

[FI,OM2]=eig(K_mat,M_mat,'qz') ;

nmode=4 ;
wn=zeros(1,nmode) ;

for nm=1:nmode 
    Tn=2*pi/sqrt(OM2(nm,nm)) ;
    wn(nm)=2*pi/Tn ;
end

wn=sort(wn) ;

ws1=wn(1) ;
fs1=ws1/(2*pi) ;

ws2=wn(2) ;
fs2=ws2/(2*pi) ;

ws3=wn(3) ;
fs3=ws3/(2*pi) ;

ws4=wn(4) ;
fs4=ws4/(2*pi) ;

% disp('fs1, fs2, fs3, fs4 =')
% disp([fs1,fs2,fs3,fs4]) ;

% Damping -----------------------------------------------------------------

damps=0.0 ; % Damping is very low!

alphad=damps*(2*ws1*ws4)/(ws1+ws4) ;
betad =damps*(2        )/(ws1+ws4) ;

C_mat=alphad*M_mat+betad*K_mat ; 

% -------------------------------------------------------------------------

lg=[1 ; 1; 1; 1] ;

%##########################################################################
% Simulink
%##########################################################################

sim('SIM_05_4DOFModel_EH.mdl') ;

% Beam 1 -----------------------
Vemf1=Vemf(:,1) ;

Sv1(ii,jj)=trapz(t,Vemf1.^2) ;
Maxv1(ii,jj)=max(abs(Vemf1)) ;

% Beam 2 -----------------------
Vemf2=Vemf(:,2) ;

Sv2(ii,jj)=trapz(t,Vemf2.^2) ;
Maxv2(ii,jj)=max(abs(Vemf2)) ;

    end 
end 

%##########################################################################
% Plot
%##########################################################################
%%
TextFont=18 ;

figure(1) ;
[X,Y]=meshgrid(Lambda03,Lambda04);
surf(X,Y,Maxv1,'LineStyle','none','FaceColor','interp','EdgeColor','none','FaceLighting','gouraud')
xlabel('\lambda_{3}','FontSize',TextFont,'FontName','Lm Roman 12') ;
ylabel('\lambda_{4}','FontSize',TextFont,'FontName','Lm Roman 12') ;
xlim([min(Lambda03) max(Lambda03)]) ;
ylim([min(Lambda04) max(Lambda04)]) ;
view(0,90)

figure(2) ;
[X,Y]=meshgrid(Lambda03,Lambda04);
surf(X,Y,Maxv2,'LineStyle','none','FaceColor','interp','EdgeColor','none','FaceLighting','gouraud')
xlabel('\lambda_{3}','FontSize',TextFont,'FontName','Lm Roman 12') ;
ylabel('\lambda_{4}','FontSize',TextFont,'FontName','Lm Roman 12') ;
xlim([min(Lambda03) max(Lambda03)]) ;
ylim([min(Lambda04) max(Lambda04)]) ;
view(0,90)

% #########################################################################

figure(3) ;
[X,Y]=meshgrid(Lambda03,Lambda04);
surf(X,Y,Sv1,'LineStyle','none','FaceColor','interp','EdgeColor','none','FaceLighting','gouraud')
xlabel('\lambda_{3}','FontSize',TextFont,'FontName','Lm Roman 12') ;
ylabel('\lambda_{4}','FontSize',TextFont,'FontName','Lm Roman 12') ;
xlim([min(Lambda03) max(Lambda03)]) ;
ylim([min(Lambda04) max(Lambda04)]) ;
view(0,90)

figure(4) ;
[X,Y]=meshgrid(Lambda03,Lambda04);
surf(X,Y,Sv2,'LineStyle','none','FaceColor','interp','EdgeColor','none','FaceLighting','gouraud')
xlabel('\lambda_{3}','FontSize',TextFont,'FontName','Lm Roman 12') ;
ylabel('\lambda_{4}','FontSize',TextFont,'FontName','Lm Roman 12') ;
xlim([min(Lambda03) max(Lambda03)]) ;
ylim([min(Lambda04) max(Lambda04)]) ;
view(0,90)

%##########################################################################
% End
%##########################################################################