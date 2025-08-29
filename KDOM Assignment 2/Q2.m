clc;
clearvars;

%define variables
syms t theta3 l3;
l1 = 20*cosd(30);
l2 = 10;
w2 = 5;

%solving for values
theta2 = w2*t;
eqns = [l3*cos(theta3)-l1+l2*cos(theta2)==0, l3*sin(theta3)-l2*sin(theta2)==0];
ans = solve(eqns,[theta3, l3]);

%simplify(ans.l3(2))
%simplify(ans.theta3(2)) 
% pls remove comments only one at a time, for some reason that only works

%result from the solving of the equations
L3 = 14.1421*(2 - 1.7321*cos(5*t))^(1/2);
th3 = 2*atan((cos(5*t) + 1.4142*(2 - 1.7321*cos(5*t))^(1/2) - 1.7321)/sin(5*t));

%derivatives
L3_d = diff(L3,t);
th3_d = diff(th3,t);
simplify(th3_d);

%double derivatives
L3_d2 = diff(L3_d,t);
th3_d2 = diff(th3_d,t);











