clc; 
clearvars;
syms t v2x v2y v3x v3y a3x a3y a4x a4y theta2 alp3 rx ry r1x r1y r2x r2y lx ly Fp F12x;

%loading forces
load("SIgasF4stroke.mat");
y1 = y.*4000;

%consts
m2 = 6.565; m3 = 3.529; m4 = 0.875;
i2 = .0044; i3 = .0082;

w = 356.05;
r = .045;
l = 3.5*r;
r1 = 0.4*r;
r2 = 0.6*l;

%time parameters
theta2 = asin((r/l)*sin(w*t));

lx = (l*cos(theta2));
ly = (l*sin(theta2));
rx = (r*cos(w*t));
ry = (r*sin(w*t));
r1x = (r1*cos(w*t));
r1y = (r1*sin(w*t));
r2x = (r2*cos(theta2));
r2y = (r2*sin(theta2));

%kinematic analysis
g2x = r1*cos(w*t);
g2y = r1*sin(w*t);

g3x = r*cos(w*t) + (l-r2)*cos(theta2);
g3y = r2*sin(theta2);

g4x = r*cos(w*t)+l*cos(theta2);
g4y = 0;

v2x = diff(g2x, t);
v2y = diff(g2y, t);

a2x = diff(v2x, t);
a2y = diff(v2y, t);

v3x = diff(g3x, t);
v3y = diff(g3y, t);

a3x = diff(v3x, t);
a3y = diff(v3y, t);

v4x = diff(g4x, t);
a4x = diff(v4x, t);

alp3 = diff(diff(theta2,t));

%force analysis
A = [1 0 1 0 0 0 0 0;
    0 1 0 1 0 0 0 0;
    -r1y r1x (r1x-rx) (ry-r1y) 0 0 0 1;
    0 0 -1 0 1 0 0 0 ;
    0 0 0 -1 0 1 0 0;
    0 0 (ly-r2y) (r2x-lx) -r2y r2x 0 0;
    0 0 0 0 -1 0 0 0;
    0 0 0 0 0 -1 1 0;];
C = [m2*a2x;
    m2*a2y;
    0;
    m3*a3x;
    m3*a3y;
    i3*alp3;
    m4*a4x-Fp;
    0];

B = A\C;
F12x = B(1)./3286.29;
T12 = B(8)./3286.29;


%plotting
t1 = linspace(0, 4*pi/w, 721);
T12exp = subs(T12, {t,Fp}, {t1, y1});

figure
plot(subs(w*t, {t}, {t1}), subs(v4x, {t}, {t1}))
title('Piston Velocity')

figure
plot(subs(w*t, {t}, {t1}), subs(a4x./3286.29, {t}, {t1}))
title('Piston Acceleration')

figure
plot(subs(w*t, {t}, {t1}), subs(F12x, {t,Fp}, {t1, y1}))
title('Shaking Force')

figure
plot(subs(w*t, {t}, {t1}), subs(T12, {t,Fp}, {t1, y1}))
title('Shaking Torque')

save torqueQ1.mat T12exp
