clear all      
clc
syms phi_d th_d Ox Oy Oz x y z h Ra Ds R phi th c3 C3 alpha10 alpha11 phi10 phi11 alpha20 alpha21 dt s1 s2 s3 s4 s5 s6 s7 s8 s9 s10 s11 s12 s13 s14 s15 k1 k2 k3 k4 k5 k6 k7 k8 k9 k10 k11 k12 k13 k14 k15 t3d Kd1 Kd2 Kd3 A1 A2 A3 t1d_d t2d_d t3d_d t1d_dd t2d_dd t3d_dd PI Xfd Yfd Xf Yf L3 t3 t1_ddd t2_ddd Y_ddd gama_ddd Z_ddd X_ddd alpha1_ddd alpha2_ddd phi1_ddd  c1 c2 Mo Io X X_d X_dd Z_d Z_dd L01 L02 H t3 q3 X Z t3_d A9 A10 A11 q3_d t3_dd q3_dd L5 L6 L1 L2 L3 L4 M8 M9 I8 I9 M1 M2 M3 M4 M5 M6 M7 Ki N I1 I2 I3 I4 I5 I6 I7 Kp Kd g a1 a2 a b1 b2 b t1 t2 Y th q1 q2 phi1 phi2 alpha1 alpha2 t1_d t2_d Y_d th_d q1_d q2_d phi1_d phi2_d alpha1_d alpha2_d t1_dd t2_dd Y_dd th_dd q1_dd q2_dd phi1_dd phi2_dd alpha1_dd alpha2_dd  A1 A2 A3 A4 A5 A6 A7 A8 a1 b1 a b a2 b2 mt1 mt2 mt3 mt4 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 z1 z2 z3 z4 z5 z6 z7 z8 z9 z10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 z11 z12 z13 z14 z15 z16 z17 z18 z19 z20 time TH TH_d TH_dd M1 M2 M3  M4 M5 I1 I2 I3 I4 I5 gama z21 z22 x21 x22 gama_d gama_dd B1 B2 B3 B4 B5 B6 B7 B8 C1 C2 C3 C4 C5 C6 C7 C8 X1 X2 X3 X4 X5 X6 X7 X8 X9 X10 X11 X12 X13 X14 X15 X16 X17 X18 X19 X20 X21 X22 u1 w1 h1 s1 u2 u3 u4 u5 u6 u7 u8 u9 u10 u11 u12 u13 u14 u15 u16 u17 u18 u19 u20 u21 u22 w2 w3 w4 w5 w6 w7 w8 w9 w10 w11 w12 w13 w14 w15 w16 w17 w18 w19 w20 w21 w22 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 h15 h16 h17 h18 h19 h20 h21 h22 s2 s3 s4 s5 s6 s7 s8 s9 s10 s11 s12 s13 s14 s15 s16 s17 s18 s19 s20 s21 s22 s1_d s2_d s1 s2 s1_dd s2_dd ss1 ss2 t1d t2d Yd q1d q2d gamad thd alpha1d alpha2d phi1d phi2d t1d_d t2d_d Yd_d q1d_d q2d_d gamad_d thd_d alpha1d_d alpha2d_d phi1d_d phi2d_d t1d_dd t2d_dd q1d_dd q2d_dd Yd_dd gamad_dd thd_dd Kp1 Kp2 Kp3 Kp4 Kd1 Kd2 Kd3 Kd4 Ki1 Ki2 Ki3 Ki4 A1d A2d A3d A4d real 
% t1=0.1;
% t2=0.4;
% t3=-0.2;
% R=0.02;
% L1=0.5;
% L2=0.5;
% L01=0.5;
% Ox=0;
% Oy=0;
% Oz=0;
t01=[cos(t1) -sin(t1)  0 0;sin(t1) cos(t1) 0 0; 0 0 1 0;0 0 0 1];
% t12=[cos(pi/2) 0 -sin(pi/2) 0;0 1 0 0;sin(pi/2) 0 cos(pi/2) 0;0 0 0 1];
t12=eye(4);
t23=[1 0 0 0; 0 cos(pi/2) -sin(pi/2) 0;0 sin(pi/2) cos(pi/2) 0;0 0 0 1];
t34=[cos(t2) -sin(t2)  0 0;sin(t2) cos(t2) 0 L01; 0 0 1 0;0 0 0 1];
t45=[cos(t3) -sin(t3)  0 L1;sin(t3) cos(t3) 0 0 ; 0 0 1  0;0 0 0 1];
t56=[cos(0) -sin(0) 0 L2;sin(0) cos(0) 0 0;0 0 1 0;0 0 0 1];
E1=t01*t12*t23*t34*t45*[R*sin(th)*cos(phi);R*sin(th)*sin(phi); R*cos(th); 1];
P11=t01*t12*t23*[0;0;0;1];
P21=t01*t12*t23*t34*[0;0;0;1];
P31=t01*t12*t23*t34*t45*[0;0;0;1];
P41=t01*t12*t23*t34*t45*t56*[0;0;0;1];
E1=t01*t12*t23*t34*t45*t56*[R*sin(th)*cos(phi);R*sin(th)*sin(phi); R*cos(th); 1];
Jac=jacobian(E1(1:3),[t1,t2,t3]);
Jd=diff(Jac,t1)*t1_d+diff(Jac,t2)*t2_d+diff(Jac,t3)*t3_d+diff(Jac,phi)*phi_d+diff(Jac,th)*th_d;
matlabFunction(Jac,'file','R_Jac','Optimize',false);
matlabFunction(Jd,'file','R_Jd','Optimize',false);
JacE1=jacobian(E1(1:3),[t1,t2,t3]);
JdE1=diff(JacE1,t1)*t1_d+diff(JacE1,t2)*t2_d+diff(JacE1,t3)*t3_d;
matlabFunction(JacE1,'file','R_JacE1','Optimize',false);
matlabFunction(JdE1,'file','R_JdE1','Optimize',false);
f1=t01*t12*t23*t34*t45*t56*[0;0;0;1]
% equation of end tip curve
Ef=(x-f1(1))^2+(y-f1(2))^2+(z-f1(3))^2;
% equation of object curve
Eo=(x-Ox)^2+(y-Oy)^2+(z-Oz)^2;
% equation of tangent of fingertip at point of (E1(1),E1(2),E1(3));
Tff=(subs(jacobian(Ef,[x,y,z])',[x,y,z],[E1(1:3)']));
matlabFunction(Tff,'file','R_Tff','Optimize',false);
Tf=Tff'*[x-E1(1);y-E1(2);z-E1(3)];
grad_Tf=(jacobian(Tf,[x,y,z]))';
% grad_Nf=jacobian((x-E1(1))/Tff(1)==(y-E1(2))/Tff(2)==(z-E1(3))/Tff(3),[x,y,z]);
grad_Nf=[diff((x-E1(1))*(Tff(2)*Tff(3)),x);diff((y-E1(2))*(Tff(1)*Tff(3)),y);diff((z-E1(3))*(Tff(2)*Tff(1)),z)];
% equation of tangent of fingertip at point of (E1(1),E1(2),E1(3));
Too=(subs(jacobian(Eo,[x,y,z])',[x,y,z],[E1(1:3)']));
matlabFunction(Too,'file','R_Too','Optimize',false)
To=Too'*[x-E1(1);y-E1(2);z-E1(3)];
grad_To=(jacobian(To,[x,y,z]))';
matlabFunction(grad_To,'file','R_No','Optimize',false);
matlabFunction(grad_Tf,'file','R_To','Optimize',false);
% grad_No=jacobian((x-E1(1))/Too(1)==(y-E1(2))/Too(2)==(z-E1(3))/Too(3),[x,y,z]);
grad_No=[diff((x-E1(1))*(Too(2)*Too(3)),x);diff((y-E1(2))*(Too(1)*Too(3)),y);diff((z-E1(3))*(Too(2)*Too(1)),z)];
%Angle bewteen two tangent
Ang1=grad_Tf'*grad_To/(norm(grad_Tf)*norm(grad_To))+1;
Ang2=grad_Nf'*grad_No/(norm(grad_Nf)*norm(grad_No))-1;
S=[Ang1,Ang2]';
% P=solve(S,[th,phi]);
matlabFunction([E1(1:3);S],'file','R_EQ1','Optimize',false);
matlabFunction([E1(1:3)],'file','R_F1','Optimize',false);
matlabFunction([S],'file','R_F2','Optimize',false);
matlabFunction(Too,'file','R_UN','Optimize',false);
% syms dt1 dt2 dt3 dth dphi real
% J2=diff(S,t1)*dt1+diff(S,t2)*dt2+diff(S,t3)*dt3+diff(S,th)*dth+diff(S,phi)*dphi;
% KS=diff(S,t1)*dt1+diff(S,t2)*dt2+diff(S,t3)*dt3;
% Jf2=[diff(S,th), diff(S,phi)];
% Jf1=[diff(E1(1:3),th) diff(E1(1:3),phi)];
% J1=diff(E1(1:3),t1)*dt1+diff(E1(1:3),t2)*dt2+diff(E1(1:3),t3)*dt3;

Constarint=(E1(1)-Ox)^2+(E1(2)-Oy)^2+(E1(3)-Oz)^2;
A=jacobian(Constarint,[t1,t2,t3]);
matlabFunction(A,'file','R_A','Optimize',false);
