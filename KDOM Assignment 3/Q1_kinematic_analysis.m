clc; 
clearvars;
syms t w v2x v2y v3x v3y a3x a3y a4x a4y theta2 r l r1 r2 alp4

theta2 = asin((r/l)*sin(w*t));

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
simplify(a2x);
simplify(a2y);

v3x = diff(g3x, t);
v3y = diff(g3y, t);

a3x = diff(v3x, t);
a3y = diff(v3y, t);
simplify(a3x);
simplify(a3y);

v4x = diff(g4x, t);
a4x = diff(v4x, t);
simplify(a4x);

alp4 = diff(diff(theta2));