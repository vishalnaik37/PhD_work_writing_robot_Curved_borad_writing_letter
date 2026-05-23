clear all      
clc
syms h R Ra Ds c3 C3 phi th alpha10 alpha11 phi10 phi11 alpha20 alpha21 dt s1 s2 s3 s4 s5 s6 s7 s8 s9 s10 s11 s12 s13 s14 s15 k1 k2 k3 k4 k5 k6 k7 k8 k9 k10 k11 k12 k13 k14 k15 t3d Kd1 Kd2 Kd3 A1 A2 A3 t1d_d t2d_d t3d_d t1d_dd t2d_dd t3d_dd PI Xfd Yfd Xf Yf L3 t3 t1_ddd t2_ddd Y_ddd gama_ddd Z_ddd X_ddd alpha1_ddd alpha2_ddd phi1_ddd  c1 c2 Mo Io X X_d X_dd Z_d Z_dd L01 L02 H t3 q3 X Z t3_d A9 A10 A11 q3_d t3_dd q3_dd L5 L6 L1 L2 L3 L4 M8 M9 I8 I9 M1 M2 M3 M4 M5 M6 M7 Ki N I1 I2 I3 I4 I5 I6 I7 Kp Kd g a1 a2 a b1 b2 b t1 t2 Y th q1 q2 phi1 phi2 alpha1 alpha2 t1_d t2_d Y_d th_d q1_d q2_d phi1_d phi2_d alpha1_d alpha2_d t1_dd t2_dd Y_dd th_dd q1_dd q2_dd phi1_dd phi2_dd alpha1_dd alpha2_dd  A1 A2 A3 A4 A5 A6 A7 A8 a1 b1 a b a2 b2 mt1 mt2 mt3 mt4 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 z1 z2 z3 z4 z5 z6 z7 z8 z9 z10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 z11 z12 z13 z14 z15 z16 z17 z18 z19 z20 time TH TH_d TH_dd M1 M2 M3  M4 M5 I1 I2 I3 I4 I5 gama z21 z22 x21 x22 gama_d gama_dd B1 B2 B3 B4 B5 B6 B7 B8 C1 C2 C3 C4 C5 C6 C7 C8 X1 X2 X3 X4 X5 X6 X7 X8 X9 X10 X11 X12 X13 X14 X15 X16 X17 X18 X19 X20 X21 X22 u1 w1 h1 s1 u2 u3 u4 u5 u6 u7 u8 u9 u10 u11 u12 u13 u14 u15 u16 u17 u18 u19 u20 u21 u22 w2 w3 w4 w5 w6 w7 w8 w9 w10 w11 w12 w13 w14 w15 w16 w17 w18 w19 w20 w21 w22 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 h15 h16 h17 h18 h19 h20 h21 h22 s2 s3 s4 s5 s6 s7 s8 s9 s10 s11 s12 s13 s14 s15 s16 s17 s18 s19 s20 s21 s22 s1_d s2_d s1 s2 s1_dd s2_dd ss1 ss2 t1d t2d Yd q1d q2d gamad thd alpha1d alpha2d phi1d phi2d t1d_d t2d_d Yd_d q1d_d q2d_d gamad_d thd_d alpha1d_d alpha2d_d phi1d_d phi2d_d t1d_dd t2d_dd q1d_dd q2d_dd Yd_dd gamad_dd thd_dd Kp1 Kp2 Kp3 Kp4 Kd1 Kd2 Kd3 Kd4 Ki1 Ki2 Ki3 Ki4 A1d A2d A3d A4d real 

t01=[1 0 0 0; 0 0 1 0;0 -1 0  0;0 0 0 1]*[cos(t1) -sin(t1)  0 0;sin(t1) cos(t1) 0 0; 0 0 1 0;0 0 0 1];
t12=eye(4);
t23=[1 0 0 0; 0 cos(pi/2) -sin(pi/2) 0;0 sin(pi/2) cos(pi/2) L01;0 0 0 1];
t34=[cos(t2) -sin(t2)  0 0;sin(t2) cos(t2) 0 0 ; 0 0 1 0;0 0 0 1];
t45=[cos(t3) -sin(t3)  0 L1;sin(t3) cos(t3) 0 0 ; 0 0 1  0;0 0 0 1];
t56=[cos(0) -sin(0) 0 L2;sin(0) cos(0) 0 0;0 0 1 0;0 0 0 1];
E1=t01*t12*t23*t34*t45*[R*sin(th)*cos(phi);R*sin(th)*sin(phi); R*cos(th); 1];

pos=E1(1:3);
EQ=pos;  % to find t1,t2,t3 for given R11
matlabFunction(EQ,'file','R_EQ','Optimize',false);
Jac=jacobian(pos(1:3),[t1,t2,t3]);
Jac_d=diff(Jac,t1)*t1_d+diff(Jac,t2)*t2_d+diff(Jac,t3)*t3_d;
matlabFunction(Jac_d,'file','R_Jd','Optimize',false);
matlabFunction(Jac,'file','R_Jac','Optimize',false);
P1=t01*[0;0;C1;1]
P2=t01*t12*t23*t34*[C2;0;0;1];
P3=t01*t12*t23*t34*t45*[C3;0;0;1];
Vc1=jacobian(P1,[t1,t2,t3])*[t1_d;t2_d;t3_d];
Vc2=jacobian(P2,[t1,t2,t3])*[t1_d;t2_d;t3_d];
Vc3=jacobian(P3,[t1,t2,t3])*[t1_d;t2_d;t3_d];

syms I1x I1xy I1xz I1y I1yz I1z I2x I2xy I2xz I1y I2yz I2z  I3x I3xy I3y I3xz I3yz I3z I2y real
I1=[I1x -I1xy -I1xz;-I1xy I1y -I1yz;-I1xz -I1yz I1z];
I2=[I2x -I2xy -I2xz;-I2xy I2y -I2yz;-I2xz -I2yz I2z];
I3=[I3x -I3xy -I3xz;-I3xy I3y -I3yz;-I3xz -I3yz I3z];

R01=[1 0 0 ; 0 0 1 ;0 -1 0]*[cos(t1) -sin(t1)  0 ;sin(t1) cos(t1) 0 ; 0 0 1 ];
R12=eye(3);
R23=[1 0 0 ; 0 cos(pi/2) -sin(pi/2) ;0 sin(pi/2) cos(pi/2) ];
R34=[cos(t2) -sin(t2)  0 ;sin(t2) cos(t2) 0 ; 0 0 1];
R45=[cos(t3) -sin(t3)  0 ;sin(t3) cos(t3) 0 ; 0 0 1];
R56=[cos(0) -sin(0) 0 ;sin(0) cos(0) 0 ;0 0 1 ];

R01_=R01*R12;
R12_=R01*R12*R23*R34;
R23_=R01*R12*R23*R34*R45*R56;

W1=R01_*[0;0;t1_d];
W2=W1+R12_*[0;0;t2_d];
W3=W2+R23_*[0;0;t3_d];

Gr=[0,g,0];
KE=0.5*simplify(M1*Vc1'*Vc1+W1'*I1*W1+M2*Vc2'*Vc2+W2'*I2*W2+M3*Vc3'*Vc3+W3'*I3*W3);
KEPE11=0.5*simplify(M1*Vc1'*Vc1+W1'*I1*W1)-M1*Gr*P1(1:3);
KEPE21=0.5*simplify(M2*Vc2'*Vc2+W2'*I2*W2)-M2*Gr*P2(1:3);

PE=M1*Gr*P1(1:3)+M2*Gr*P2(1:3)+M3*Gr*P3(1:3);
L=KE-PE;
KEd=jacobian(KE,[t1_d,t2_d,t3_d])';
Mass=jacobian(KEd,[t1_d,t2_d,t3_d])
Damp=jacobian(KEd,[t1,t2,t3])*[t1_d;t2_d;t3_d]-jacobian(KE,[t1,t2,t3])';
Gra=jacobian(PE,[t1,t2,t3])'
matlabFunction(Mass,'file','R_M','Optimize',false);
matlabFunction(Damp,'file','R_damp','Optimize',false);
matlabFunction(Gra,'file','R_Gra','Optimize',false);
T=Mass*[t1_dd;t2_dd;t3_dd]+Damp+Gra;

KEPE1=0.5*simplify(M1*Vc1'*Vc1+W1'*I1*W1)-M1*Gr*P1(1:3);
KEPE2=0.5*simplify(M2*Vc2'*Vc2+W2'*I2*W2)-M2*Gr*P2(1:3);
KEPE3=0.5*simplify(M3*Vc3'*Vc3+W3'*I3*W3)-M3*Gr*P3(1:3);

KP=KEPE1 +KEPE2+KEPE3;
% DE1=jacobian(KP,d2)';
% DE2=jacobian(DE1,[t1_d,t2_d,t3_d,t1,t2,t3])*[d3,d2]'+jacobian(KP,d1)'-jacobian(KE,[t1,t2,t3])';

%%
Po1=t01*[0;0;0;1]
Po2=t01*t12*t23*t34*[0;0;0;1];
Po3=t01*t12*t23*t34*t45*[0;0;0;1];
Vo1=jacobian(Po1,[t1,t2,t3])*[t1_d;t2_d;t3_d];
Vo2=jacobian(Po2,[t1,t2,t3])*[t1_d;t2_d;t3_d];
Vo3=jacobian(Po3,[t1,t2,t3])*[t1_d;t2_d;t3_d];

d1=[t1,t2,t3];
d2=[t1_d,t2_d,t3_d];
d3=[t1_dd,t2_dd,t3_dd];

%%
Wc1=W1;
Wc2=W2;
Wc3=W3;
Wx1=skew(0,t1_d,0);
Wx2=skew(0,0,t1_d+t2_d);
Wx3=skew(0,0,t1_d+t2_d+t3_d);
Gr=[0,g,0];

PC1=R01_*[0;0;C1];
PC2=R12_*[C2;0;0];
PC3=R23_*[C3;0;0];

I01=I1+M1*skew(PC1(1),PC1(2),PC1(3))*skew(PC1(1),PC1(2),PC1(3))';
I02=I2+M2*skew(PC2(1),PC2(2),PC2(3))*skew(PC2(1),PC2(2),PC2(3))';
I03=I3+M3*skew(PC3(1),PC3(2),PC3(3))*skew(PC3(1),PC3(2),PC3(3))';

JI1=jacobian(Wc1'*I1*Wc1,[I1x  I1xy  I1xz I1y  I1yz I1z]);
JM1=subs(Wc1'*M1*skew(PC1(1),PC1(2),PC1(3))*skew(PC1(1),PC1(2),PC1(3))'*Wc1,[M1,C1],[1,1]);

JI2=jacobian(Wc2'*I2*Wc2,[I2x  I2xy  I2xz I2y  I2yz I2z]);
JM2=subs(Wc2'*M2*skew(PC2(1),PC2(2),PC2(3))*skew(PC2(1),PC2(2),PC2(3))'*Wc2,[M2,C2],[1,1]);

JI3=jacobian(Wc3'*I3*Wc3,[I3x  I3xy  I3xz I3y  I3yz I3z]);
JM3=subs(Wc3'*M3*skew(PC3(1),PC3(2),PC3(3))*skew(PC3(1),PC3(2),PC3(3))'*Wc3,[M3,C3],[1,1]);

KEPE1=0.5*simplify(M1*Vc1'*Vc1+W1'*I1*W1)-M1*Gr*P1(1:3);
KEPE2=0.5*simplify(M2*Vc2'*Vc2+W2'*I2*W2)-M2*Gr*P2(1:3);
KEPE3=0.5*simplify(M3*Vc3'*Vc3+W3'*I3*W3)-M3*Gr*P3(1:3);

Y11=[0.5*Vo1(1:3)'*Vo1(1:3)-Gr*Po1(1:3),(Vo1(1:3)'*skew(W1(1),W1(2),W1(3))-Gr)*R01_,0.5*JI1,0.5*JM1];
Y21=[0.5*Vo2(1:3)'*Vo2(1:3)-Gr*Po2(1:3),(Vo2(1:3)'*skew(W2(1),W2(2),W2(3))-Gr)*R12_,0.5*JI2,0.5*JM2];
Y31=[0.5*Vo3(1:3)'*Vo3(1:3)-Gr*Po3(1:3),(Vo3(1:3)'*skew(W3(1),W3(2),W3(3))-Gr)*R23_,0.5*JI3,0.5*JM3];

S11=[M1,M1*[0;0;C1]',I1x,I1xy,I1xz,I1y,I1yz,I1z,M1*C1^2];
S21=[M2,M2*[C2;0;0]',I2x,I2xy,I2xz,I2y,I2yz,I2z,M2*C2^2];
S31=[M3,M3*[C3;0;0]',I3x,I3xy,I3xz,I3y,I3yz,I3z,M3*C3^2];

Y1_=simplify([Y11 Y21 Y31]);
S1_=simplify([S11 S21 S31]);

K1=simplify(Y11*S11'-KEPE1);
K2=simplify(Y21*S21'-KEPE2);
K3=simplify(Y31*S31'-KEPE3);


matlabFunction(Y11,'file','R_Y11','Optimize',false);
matlabFunction(Y21,'file','R_Y21','Optimize',false);
matlabFunction(Y31,'file','R_Y31','Optimize',false);

Ld=jacobian(subs(Y1_,g,0),d2)';
Ld_d=diff(Ld,t1)*(t1d_d+A1*(t1d-t1))+diff(Ld,t2)*(t2d_d+A2*(t2d-t2))+diff(Ld,t3)*(t3d_d+A3*(t3d-t3))+...
    diff(Ld,t1_d)*(t1d_dd+A1*(t1d_d-t1_d))+diff(Ld,t2_d)*(t2d_dd+A2*(t2d_d-t2_d))+diff(Ld,t3_d)*(t3d_dd+A3*(t2d_d-t2_d))-...
    jacobian(subs(Y1_,[t1_d,t2_d,t3_d,t1_dd,t2_dd,t3_dd],[0,0,0,0,0,0]),d1)'-jacobian(subs(Y1_,g,0),d1)';

Ld_dA=diff(Ld,t1)*(t1d_d)+diff(Ld,t2)*(t2d_d)+diff(Ld,t3)*(t3d_d)+...
    diff(Ld,t1_d)*(t1d_dd)+ diff(Ld,t2_d)*(t2d_dd)+diff(Ld,t3_d)*(t3d_dd)-...
    jacobian(subs(Y1_,[t1_d,t2_d,t3_d,t1_dd,t2_dd,t3_dd],[0,0,0,0,0,0]),d1)'-jacobian(subs(Y1_,g,0),d1)';

% 
% Ld_dA=diff(Ld,t1)*(t1_d)+diff(Ld,t2)*(t2_d)+diff(Ld,t3)*(t3_d)+...
%     diff(Ld,t1_d)*(t1_dd)+ diff(Ld,t2_d)*(t2_dd)+diff(Ld,t3_d)*(t3_dd)-...
%     jacobian(subs(Y1_,[t1_d,t2_d,t3_d,t1_dd,t2_dd,t3_dd],[0,0,0,0,0,0]),d1)'-jacobian(subs(Y1_,g,0),d1)';


P= find(all(Ld_d==0))
% ans- 1     2     3     4     5     6     7     9    10    11    12    15
LDD=[Ld_dA(1:3,8),Ld_dA(1:3,13:14),Ld_dA(1:3,16:33)];
S=[S1_(8),S1_(13:14),S1_(16:33)];
matlabFunction(LDD,'file','R_Y1_','Optimize',false);
matlabFunction(S,'file','R_S1_','Optimize',false);
% LdA1=diff(Ld,t1)*(t1_d)+diff(Ld,t2)*(t2_d)+diff(Ld,t3)*(t3_d)+...
%     diff(Ld,t1_d)*(t1_dd)+ diff(Ld,t2_d)*(t2_dd)+diff(Ld,t3_d)*(t3_dd)-...
%     jacobian(subs(Y1_,[t1_d,t2_d,t3_d,t1_dd,t2_dd,t3_dd],[0,0,0,0,0,0]),d1)'-jacobian(subs(Y1_,g,0),d1)';
% LDD1=[LdA1(1:3,8),LdA1(1:3,13:14),LdA1(1:3,16:33)];
EQ1=LDD*S';
% EQ1_=Ld_dA*S1_'
EQ2=simplify(subs((EQ1-T),[t1,t2,t3],[0,0,0]))

I1y=S(1);
I2x=S(4);
I2xy=S(5);
I2xz=S(6);
I2y=S(7);
I2yz=S(8);
I2z=S(9);
C2=S(10)/S(2);
M2=S(10)/C2^2;
M3=S(11);
C3=S(12)/S(11);
I3x=S(15);
I3xy=S(16);
I3xz=S(17);
I3y=S(18);
I3yz=S(19);
I3z=S(20);
NM=[I1y,I2x,I2xy,I2xz,I2y,I2yz,I2z,C2,M2,M3,C3,I3x,I3xy,I3xz,I3y,I3yz,I3z]'

