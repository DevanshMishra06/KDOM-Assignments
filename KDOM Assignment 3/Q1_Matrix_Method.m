clc; 
clearvars;
load("SIgasF4stroke.mat")
Fp = y;

%time 
r = 1;
l = 3.5;
r1 = 0.4;
r2 = 0.6*3.5;
w = 356.05;
t = linspace(0,(4*pi)/w,721);
theta2 = asin((r/l)*sin(w*t));

%Mass and time dependant constants constants
m2 = 6.565; m3 = 3.529; m4 = 0.875;
i2 = .0044; i3 = .0082;
lx = 3.5*cos(theta2);
ly = 3.5*sin(theta2);
rx = cos(w*t);
ry = sin(w*t);
r1x = 0.4*cos(w*t);
r1y = 0.4*sin(w*t);
r2x = 0.6*3.5*cos(theta2);
r2y = 0.6*3.5*sin(theta2);

%initialise required force parameters
F12x = zeros([1,721]);
T12 = zeros([1,721]);
a4x = zeros([1,721]);

for i = 1:721
%define the kinematic parameters
a2x = -r1*w^2*cos(t(i)*w);
a2y = -r1*w^2*sin(t(i)*w);

a3x = (r^2*w^2*sin(t(i)*w)^2*(l - r2))/(l^2*(1 - (r^2*sin(t(i)*w)^2)/l^2)^0.5000) - (r^2*w^2*cos(t(i)*w)^2*(l - r2))/(l^2*(1 - (r^2*sin(t(i)*w)^2)/l^2)^0.5000) - r*w^2*cos(t(i)*w) - (r^4*w^2*cos(t(i)*w)^2*sin(t(i)*w)^2*(l - r2))/(l^4*(1 - (r^2*sin(t(i)*w)^2)/l^2)^1.5000);
a3y = -(r*r2*w^2*sin(t(i)*w))/l;

a4x(i) = -(r*w^2*(r^3*sin(t(i)*w)^4 + l^3*cos(t(i)*w)*(1 - (r^2*sin(t(i)*w)^2)/l^2)^1.5000 + l^2*r*cos(t(i)*w)^2 - l^2*r*sin(t(i)*w)^2))/(l^3*(1 - (r^2*sin(t(i)*w)^2)/l^2)^1.5000);
alp3 = (r^3*t(i)^2*cos(t(i)*w)^2*sin(t(i)*w))/(l^3*(1 - (r^2*sin(t(i)*w)^2)/l^2)^1.5000) - (r*t(i)^2*sin(t(i)*w))/(l*(1 - (r^2*sin(t(i)*w)^2)/l^2)^0.5000);


%solving the force equations, using [A][B] = [C], [B] = [C][A]-1

A = [1 0 1 0 0 0 0 0;
    0 1 0 1 0 0 0 0;
    -r1y(i) r1x(i) r1x(i)-rx(i) ry(i)-r1y(i) 0 0 0 1;
    0 0 -1 0 1 0 0 0 ;
    0 0 0 -1 0 1 0 0;
    0 0 ly(i)-r2y(i) r2x(i)-lx(i) -r2y(i) r2x(i) 0 0;
    0 0 0 0 -1 0 0 0;
    0 0 0 0 0 1 -1 0;];
C = [m2*a2x m2*a2y 0 m3*a3x m3*a3y i3*alp3 m4*a4x(i)-Fp(i) 0];
B = inv(A)*C.';
T12(i) = B(8);
F12x(i) = B(1);

end

%plot(w*t, F12x);
plot(t, T12);







