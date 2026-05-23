clear all
clc
R=0.2;
% t10=-6.9387e-04;t1s=-pi/2;th1=2.2086e-04;
% t20=-1.5708;t2s=-pi/2;th2=-1.5701:-0.01:-0.5;
% t30=-pi/2;t3s=0;th3=-0.5;
t10=-6.9387e-04;t1s=-pi/5;th1=2.2086e-04;
t20=-pi/5;t2s=-pi/5;th2=-pi/2:-0.01:-0.5;
t30=-pi/5;t3s=0;th3=-0.5;
t10_d=0;
t20_d=0;
t30_d=0;
t10_dd=0;
t20_dd=0;
t30_dd=0; 
th10=0;
th1s=0.5;
th10_d=0;
th10_dd=0;
i=0;
x0=0.6;
y0=0.6;
z0=0.25;
for t=0:0.1:50
    i=i+1;
ts=50;
th=0;
th1=0.5;
[t1,t1_d,t1_dd]=para_(t10,t10_d,t10_dd,t,ts,t1s);  %phi
[t2,t2_d,t2_dd]=para_(t20,t20_d,t20_dd,t,ts,t2s);  %phi1
[t3,t3_d,t3_dd]=para_(t30,t30_d,t30_dd,t,ts,t3s);  %th2
[th1,th1_d,th1_dd]=para_(th10,th10_d,th10_dd,t,ts,th1s);  %th1
% PHI(i)=t1;
% PHI1(i)=t2;
% TH2(i)=t3;
% TH1(i)=th1;
x1=R*sin(t1)*cos(th)+x0;
y1=R*sin(t1)*sin(th)+y0;
z1=R*cos(t1)+z0;
x1_d=R*cos(t1)*cos(th)*t1_d;
y1_d=R*cos(t1)*sin(th)*t1_d;
z1_d=-R*sin(t1)*t1_d;
x1_dd=R*cos(t1)*cos(th)*t1_dd-R*sin(t1)*cos(th)*t1_d*t1_d;
y1_dd=R*cos(t1)*sin(th)*t1_dd-R*sin(t1)*sin(th)*t1_d*t1_d;
z1_dd=R*sin(t1)*t1_dd-R*cos(t1)*t1_d*t1_d;
x2=R*sin(t2)*cos(th1)+x0;
y2=R*sin(t2)*sin(th1)+y0;
z2=R*cos(t2)+z0;
x2_d=-R*sin(t2)*sin(th1)*th1_d;
y2_d=R*sin(t2)*cos(th1)*th1_d;
z2_d=0;
x2_dd=R*sin(t2)*sin(th1)*th1_dd-R*sin(t2)*cos(th1)*th1_d*th1_d;
y2_dd=R*sin(t2)*cos(th1)*th1_dd-R*sin(t2)*sin(th1)*th1_d*th1_d;
z2_dd=0;
x3=R*sin(t3)*cos(th1s)+x0;
y3=R*sin(t3)*sin(th1s)+y0;
z3=R*cos(t3)+z0;
x3_d=R*cos(t3)*cos(th1s)*t3_d;
y3_d=R*cos(t3)*sin(th1s)*t3_d;
z3_d=-R*sin(t3)*t3_d;
x3_dd=R*cos(t3)*cos(th1s)*t3_dd-R*sin(t3)*cos(th1s)*t3_d*t3_d;
y3_dd=R*cos(t3)*sin(th1s)*t3_dd-R*sin(t3)*sin(th1s)*t3_d*t3_d;
z3_dd=-R*sin(t3)*t3_dd-R*cos(t3)*t3_d*t3_d;
X(:,i)=[x1  x2 x3]';
Y(:,i)=[y1 y2 y3]';
Z(:,i)=[z1  z2 z3]';
X_d(:,i)=[x1_d  x2_d x3_d]';
Y_d(:,i)=[y1_d  y2_d y3_d]';
Z_d(:,i)=[z1_d  z2_d z3_d]';
X_dd(:,i)=[x1_dd  x2_dd x3_dd]';
Y_dd(:,i)=[y1_dd  y2_dd y3_dd]';
Z_dd(:,i)=[z1_dd  z2_dd z3_dd]';
T(:,i)=[t;t+ts+0.1;t+2*ts+2*0.1];
end
Time=[0:0.1:ts,ts+0.1:0.1:2*ts+0.1,2*ts+0.2:0.1:3*ts+0.2];
PP=[X(1,:) X(2,:) X(3,:);Y(1,:) Y(2,:) Y(3,:);Z(1,:) Z(2,:) Z(3,:)];
Pd=[X_d(1,:) X_d(2,:) X_d(3,:);Y_d(1,:) Y_d(2,:) Y_d(3,:);Z_d(1,:) Z_d(2,:) Z_d(3,:)];
Pdd=[X_dd(1,:) X_dd(2,:) X_dd(3,:);Y_dd(1,:) Y_dd(2,:) Y_dd(3,:);Z_dd(1,:) Z_dd(2,:) Z_dd(3,:)];
Z0=[0.1,0.2,0.3,0.5,0.6]'*0.001;
L1=0.5;
L2=0.5;
L3=0.5;
L01=0.5;
Ox=0.6;
Oy=0.6;
Oz=0.25;
r = 0.2;
R=0.02;    
h=0.0001;
for p=1:501
for n=1:1:200*30
    t1=Z0(1);
    t2=Z0(2);
    t3=Z0(3);
    th=Z0(4);
    phi=Z0(5);
EQ =  R_EQ1(L01,L1,L2,Ox,Oy,Oz,R,phi,t1,t2,t3,th)-[PP(:,p);0;0];
EQt1 = R_EQ1(L01,L1,L2,Ox,Oy,Oz,R,phi,t1+h,t2,t3,th)-[PP(:,p);0;0];
EQt2 = R_EQ1(L01,L1,L2,Ox,Oy,Oz,R,phi,t1,t2+h,t3,th)-[PP(:,p);0;0];
EQt3 = R_EQ1(L01,L1,L2,Ox,Oy,Oz,R,phi,t1,t2,t3+h,th)-[PP(:,p);0;0];
EQth = R_EQ1(L01,L1,L2,Ox,Oy,Oz,R,phi,t1,t2,t3,th+h)-[PP(:,p);0;0];
EQp1 = R_EQ1(L01,L1,L2,Ox,Oy,Oz,R,phi+h,t1,t2,t3,th)-[PP(:,p);0;0];
Jac=([EQt1 EQt2 EQt3 EQth EQp1]-[EQ EQ EQ EQ EQ])/h;
Z1=Z0-inv(Jac)*EQ;
err=abs(Z1-Z0);
if err(1)<=0.0001 && err(2)<=0.0001&& err(3)<=0.0001 && err(4)<=0.0001&& err(5)<=0.000001
    disp('completed');
    break;
else Z0=Z1;
end
end

if err(1)>0.001 && err(2)>0.001&& err(3)>0.001 && err(4)>0.001&& err(5)>0.001
    disp('completed');
    break;
end
ang(:,p)=wrapToPi([t1;t2;t3]);
grad_No = R_No(L01,L1,L2,Ox,Oy,Oz,R,phi,t1,t2,t3,th);
Normal=grad_No/norm(grad_No);
grad_To = R_To(R,phi,t1,t2,t3,th);
Tangent=grad_To/norm(grad_To);
Too = R_Too(L01,L1,L2,Ox,Oy,Oz,R,phi,t1,t2,t3,th);
N=Too/norm(Too);
Tff = R_Tff(R,phi,t1,t2,t3,th);
A1_(:,p)=Tff/norm(Tff);
% A(:,p)=A1_;
DD_=inv(Jac)*[Pd(:,p);0;0];
phi_d=DD_(4);
th_d=DD_(5);
DD(:,p)=inv(Jac)*[Pd(:,p);0;0];
% [J1d,J2d,J3d,J4d]=Jac_fd(L01,L1,L2,R,phi,t1,t2,t3,th,t1_d,t2_d,t3_d,th_d,phi_d,Ox,Oy,Oz);
% Jd=[J1d J2d;J4d J3d];
DDD(:,p)=inv(Jac)*([Pdd(:,p);0;0]);
% DDD(:,p)=inv(Jac)*([Pdd(:,p);0;0]-Jd*inv(Jac)*[Pd(:,p);0;0]);
t01=[cos(t1) -sin(t1)  0 0;sin(t1) cos(t1) 0 0; 0 0 1 0;0 0 0 1];
% t12=[cos(pi/2) 0 -sin(pi/2) 0;0 1 0 0;sin(pi/2) 0 cos(pi/2) 0;0 0 0 1];
t12=eye(4);
t23=[1 0 0 0; 0 cos(pi/2) -sin(pi/2) 0;0 sin(pi/2) cos(pi/2) 0;0 0 0 1];
t34=[cos(t2) -sin(t2)  0 0;sin(t2) cos(t2) 0 L01; 0 0 1 0;0 0 0 1];
t45=[cos(t3) -sin(t3)  0 L1;sin(t3) cos(t3) 0 0 ; 0 0 1  0;0 0 0 1];
t56=[cos(0) -sin(0) 0 L2;sin(0) cos(0) 0 0;0 0 1 0;0 0 0 1];
E1=t01*t12*t23*t34*t45*t56*[0;0; 0; 1];
P11=t01*t12*t23*[0;0;0;1];
P21=t01*t12*t23*t34*[0;0;0;1];
P31=t01*t12*t23*t34*t45*[0;0;0;1];
P41=t01*t12*t23*t34*t45*t56*[0;0;0;1];
P51=t01*t12*t23*t34*t45*t56*[R*sin(th)*cos(phi);R*sin(th)*sin(phi); R*cos(th); 1];
[X_,Y_,Z_] = sphere;     
X2 = X_ * r;
Y2 = Y_ * r;
Z2 = Z_ * r;
X3 = X_ * R;
Y3 = Y_ * R;   
Z3 = Z_ * R;
X3_ = X_ * R*0.01;
Y3_ = Y_ * R*0.01;   
Z3_ = Z_ * R*0.01;
hold on;
L11=line([P11(1) P21(1)],[P11(2) P21(2)],[P11(3) P21(3)]);
L21=line([P21(1) P31(1)],[P21(2) P31(2)],[P21(3) P31(3)]);
L31=line([P31(1) P41(1)],[P31(2) P41(2)],[P31(3) P41(3)]);
L41=line([P51(1) P41(1)],[P51(2) P41(2)],[P51(3) P41(3)]);
L51=line([Ox P41(1)],[Oy P41(2)],[Oz P41(3)]);
Object=surf(X2+Ox,Y2+Oy,Z2+Oz);
FingerTip=surf(X3+E1(1),Y3+E1(2),Z3+E1(3));
surf(X3_+P51(1),Y3_+P51(2),Z3_+P51(3));
axis equal;
grid on;
xlabel('X');
ylabel('Y');
zlabel('Z');
pause(0.1 );
delete(L11);
delete(L21);
delete(L31);
delete(L41);
delete(L51);
delete(Object);
delete(FingerTip);
hold off;  
end
Kp1=1440;
Kp2=10000;
Kp3=5000;
Kpf=0.01;
Kif=0.5;
Kd1=2*sqrt(Kp1);
Kd2=2*sqrt(Kp2); 
Kd3=2*sqrt(Kp3);
A1=diag([1*0.001,2*0.005,3,4,5,6,7*0.001,8,9*0.00100,100*0.001,11*0.001,12*0.001,13,14,15,16,17,18*0.001,19,20*0.001,21*0.001])*0.1;
Too = R_UN(L01,L1,L2,Ox,Oy,Oz,R,phi,t1,t2,t3,th);
A=Too/norm(Too);
%%
% Kp1=5000
% Kp2=50000
% Kp3=60000
Kp1=144;
Kp2=125;
Kp3=160;
Kpf=0.01;
Kif=8;
Kp1=250;
Kp2=Kp1;Kp3=Kp1;
Kd1=2*sqrt(Kp1);
Kd2=2*sqrt(Kp2);
Kd3=2*sqrt(Kp3);

% sim('Final_Adaptive_Curved_object_Friction_14_07_24ME1');
% Pxd=ans.ScopeData2.signals(1).values;
% Pyd=ans.ScopeData2.signals(2).values;
% Pzd=ans.ScopeData2.signals(3).values;
% Pxa=ans.ScopeData2.signals(4).values;
% Pya=ans.ScopeData2.signals(5).values;
% Pza=ans.ScopeData2.signals(6).values;
% Time=ans.ScopeData2.time;
% 
% Fa=ans.ScopeData1.signals(1).values;
% Fd=ans.ScopeData1.signals(2).values;
% TimeF=ans.ScopeData1.time;
% 
% ErrorDes=[Pxd(:,1:end);Pyd(:,1:end);Pzd(:,1:end)];
% ErrorAct=[Pxa(:,1:end);Pya(:,1:end);Pya(:,1:end)];
% ErrorF=[TimeF;Fd;Fa];
% M1_0=[Time_';ErrorDes;ErrorAct];
% save('AdaptivePosME.mat', 'M1_0');
% save('AdaptiveForceME.mat', 'ErrorF');
