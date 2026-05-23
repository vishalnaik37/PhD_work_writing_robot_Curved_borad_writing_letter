clear
% function y=Trajectory_planning_R(R,t10,t1s,th)
th=0;

R=0.2;
t10=pi/4;
t1s=-pi/4;
Z0=0.01;
x0=0.6;
y0=0.6;
z0=0.25;
h=0.0001;
Rc=norm([R*sin((t10-t1s)/4)*cos(th)+x0;
R*sin((t10-t1s)/2)*sin(th)+y0;
R*cos((t10-t1s)/2)+z0]-[R*sin(t10)*cos(th)+x0;
R*sin(t10)*sin(th)+y0;
R*cos(t10)+z0]);
j=0;
for t1=pi/4:0.01:pi/2
    j=j+1
for k=0:30
    theta=Z0;
    th=0;
Eq=norm([R*sin((t10-t1s)/4)*cos(th)+x0;
R*sin((t10-t1s)/4)*sin(th)+y0;
R*cos((t10-t1s)/4)+z0]-[R*sin(t1)*cos(th)+x0;
R*sin(t1)*sin(th)+y0;
R*cos(t1)+z0])-Rc;
Eqth=norm([R*sin((t10-t1s)/4)*cos(th)+x0;
R*sin((t10-t1s)/4)*sin(th)+y0;
R*cos((t10-t1s)/4)+z0]-[R*sin(t1)*cos(theta+h)+x0;
R*sin(t1)*sin(theta+h)+y0;
R*cos(t1)+z0])-Rc;
Jac=(Eq-Eqth)/h;
Z1=Z0-inv(Jac)*Eq
error=abs(Z1-Z0);
if error<=0.001
    disp('Completed');
    break;
else
    Z0=Z1;
end

end
X1(j)=R*sin(t1)*cos(theta+h)+x0;
Y1(j)=R*sin(t1)*sin(theta+h)+y0;
Z1(j)=R*cos(t1)+z0;
end

Rc1=norm([R1*sin((t10-t1s)/4)*cos(th)+x0;
R1*sin((t10-t1s)/2)*sin(th)+y0;
R1*cos((t10-t1s)/2)+z0]-[R1*sin(t10)*cos(th)+x0;
R1*sin(t10)*sin(th)+y0;
R1*cos(t10)+z0]);
for t1=pi/2:-0.01:pi/4
    j=j+1;
    R1=0.3;
for k=0:30
    theta=Z0;
    th=0;
Eq=norm([R1*sin((t10-t1s)/4)*cos(th)+x0;
R1*sin((t10-t1s)/2)*sin(th)+y0;
R1*cos((t10-t1s)/2)+z0]-[R1*sin(t1)*cos(th)+x0;
R1*sin(t1)*sin(th)+y0;
R1*cos(t1)+z0])-Rc;
Eqth=norm([R1*sin((t10-t1s)/4)*cos(th)+x0;
R1*sin((t10-t1s)/2)*sin(th)+y0;
R1*cos((t10-t1s)/2)+z0]-[R1*sin(t1)*cos(theta+h)+x0;
R1*sin(t1)*sin(theta+h)+y0;
R1*cos(t1)+z0])-Rc;
Jac=(Eq-Eqth)/h;
Z1=Z0-inv(Jac)*Eq
error=abs(Z1-Z0);
if error<=0.001
    disp('Completed');
    break;
else
    Z0=Z1;
end

end
X2(j)=R*sin(t1)*cos(theta+h)+x0;
Y2(j)=R*sin(t1)*sin(theta+h)+y0;
Z2(j)=R*cos(t1)+z0;
end