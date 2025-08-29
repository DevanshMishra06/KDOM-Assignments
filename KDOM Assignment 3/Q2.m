clc;
clearvars;
syms t Fg;

load("SIgasF4stroke.mat");
load("torqueQ1.mat");

%constants
m2 = 6.565; m3 = 3.529; m4 = 0.875;
w = 356.05;
r = .045;l = 3.5*r;r1 = 0.4*r;r2 = 0.6*l;

%calculating lump masses
%crank
m2a = m2*r1/r;
m2o = m2 - m2a;

%connecting rod
m3a = r2*m3/l;
m3b = m3 - m3a;

%shaking force
F = -(m3a+m2a)*r*w*w*cosd(t) - (m3b+m4)*r*w*w*(cosd(t)+r*cosd(2*t)./l);

%shaking torque
Ts = 0.5*m3b*r*r*w*w*(r*0.5*sind(t)/l - sind(2*t) - 3*0.5*r*sind(3*t));
Tg = Fg*r*(sind(t) + r*0.5*sind(2*t)/l);

t1 = linspace(0, 720, 721);
Texp = subs(Tg+Ts, {t,Fg}, {t1, y});

figure
plot(subs(t, {t}, {t1}), subs(F, {t}, {t1}))
title('Shaking Force')

figure
plot(subs(t, {t}, {t1}), subs(Ts, {t}, {t1}))
title('Shaking Torque')

figure
plot(subs(t, {t}, {t1}), subs(Tg, {t,Fg}, {t1, y}))
title('Gas Torque')

figure
plot(subs(t, {t}, {t1}), subs(Tg+Ts, {t,Fg}, {t1, y}))
title('Total Torque')

figure
plot(subs(t, {t}, {t1}), abs(T12exp-subs(Tg+Ts, {t,Fg}, {t1, y})))
hold on
plot(subs(t, {t}, {t1}),T12exp)
hold on
plot(subs(t, {t}, {t1}), subs(Tg+Ts, {t,Fg}, {t1, y}))
title('Error')

save torqueQ2.mat Texp

