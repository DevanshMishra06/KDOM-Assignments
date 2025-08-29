clc;
clearvars;
%initialise parameters
w2 = 5;
dt = pi/(30*1000);
lg = 20*cosd(30);
lp = 20;
s = 15*cosd(30);

%initialise variables
t= zeros([1,1000]);
th2 = zeros([1,1000]);
th2_d = zeros([1,1000]);
th3 = zeros([1,1000]);
th3_d = zeros([1,1000]);
th3_d2 = zeros([1,1000]);
l3 = zeros ([1,1000]);
l3_d = zeros([1,1000]);
l3_d2 = zeros([1,1000]);
v3 = zeros([1,1000]);
a3 = zeros([1,1000]);
v4 = zeros([1,1000]);
a4 = zeros([1,1000]);
v5 = zeros([1,1000]);
a5 = zeros([1,1000]);
vp = zeros([1,1000]);
ap = zeros([1,1000]);

%loop through t to get values of velocities and accelerations
t(1) = 0;

for i = 1:1000
    %define radial and angular parameters timewise
    th2(i) = w2*t(i);
    th2_d(i) = w2;
    th3(i) = 2*atan((cos(5*t(i)) + 1.4142*(2 - 1.7321*cos(5*t(i)))^(1/2) - 1.7321)/sin(5*t(i)));
    th3_d(i) = -((2*(5*sin(5*t(i)) - (6.1238*sin(5*t(i)))/(2 - 1.7321*cos(5*t(i)))^0.5000))/sin(5*t(i)) + (10*cos(5*t(i))*(cos(5*t(i)) + 1.4142*(2 - 1.7321*cos(5*t(i)))^(1/2) - 1.7321))/sin(5*t(i))^2)/((cos(5*t(i)) + 1.4142*(2 - 1.7321*cos(5*t(i)))^(1/2) - 1.7321)^2/sin(5*t(i))^2 + 1);
    th3_d2(i) = ((20*cos(5*t(i))*(5*sin(5*t(i)) - (6.1238*sin(5*t(i)))/(2 - 1.7321*cos(5*t(i)))^0.5000))/sin(5*t(i))^2 - (2*(25*cos(5*t(i)) + (26.5178*sin(5*t(i))^2)/(2 - 1.7321*cos(5*t(i)))^1.5000 - (30.6192*cos(5*t(i)))/(2 - 1.7321*cos(5*t(i)))^0.5000))/sin(5*t(i)) + (2*(25*cos(5*t(i)) + 35.3550*(2 - 1.7321*cos(5*t(i)))^(1/2) - 43.3025))/sin(5*t(i)) + (100*cos(5*t(i))^2*(cos(5*t(i)) + 1.4142*(2 - 1.7321*cos(5*t(i)))^(1/2) - 1.7321))/sin(5*t(i))^3)/((cos(5*t(i)) + 1.4142*(2 - 1.7321*cos(5*t(i)))^(1/2) - 1.7321)^2/sin(5*t(i))^2 + 1) - (2*((5*sin(5*t(i)) - (6.1238*sin(5*t(i)))/(2 - 1.7321*cos(5*t(i)))^0.5000)/sin(5*t(i)) + (5*cos(5*t(i))*(cos(5*t(i)) + 1.4142*(2 - 1.7321*cos(5*t(i)))^(1/2) - 1.7321))/sin(5*t(i))^2)*((10*cos(5*t(i))*(cos(5*t(i)) + 1.4142*(2 - 1.7321*cos(5*t(i)))^(1/2) - 1.7321)^2)/sin(5*t(i))^3 + (2*(5*sin(5*t(i)) - (6.1238*sin(5*t(i)))/(2 - 1.7321*cos(5*t(i)))^0.5000)*(cos(5*t(i)) + 1.4142*(2 - 1.7321*cos(5*t(i)))^(1/2) - 1.7321))/sin(5*t(i))^2))/((cos(5*t(i)) + 1.4142*(2 - 1.7321*cos(5*t(i)))^(1/2) - 1.7321)^2/sin(5*t(i))^2 + 1)^2;
    l3(i) = 14.1421*(2 - 1.7321*cos(5*t(i)))^(1/2);
    l3_d(i) = (61.2388*sin(5*t(i)))/(2 - 1.7321*cos(5*t(i)))^0.5000;
    l3_d2(i) = (306.1941*cos(5*t(i)))/(2 - 1.7321*cos(5*t(i)))^0.5000 - (265.1794*sin(5*t(i))^2)/(2 - 1.7321*cos(5*t(i)))^1.5000;
    
    %velocities and acceleration

    %link 3
    v3(i) = (l3_d(i)^2+(l3(i)*th3_d(i))^2)^.500;
    a3(i) = ((l3_d2(i)-l3(i)*th3_d(i)*th3_d(i))^2 + (l3(i)*th3_d2(i) + 2*th3_d(i)*l3_d(i))^2)^.500;

    %link 4
    v4(i) = s*(sec(th3(i))^2)*th3_d(i);
    a4(i) = s*(sec(th3(i))^2)*(th3_d2(i)+2*tan(th3(i))*th3_d(i)*th3_d(i));

    %point p
    v5(i) = lp*th3_d(i);
    a5(i) = ((lp*th3_d2(i))^2+(20*(th3_d(i))^2)^2)^.500;

    %update time
    t(i+1) = t(i) + dt;
end

%values at end positions
display('v3')
v3(1000)
display('a3')
a3(1000)
display('v4')
v4(1000)
display('a4')
a4(1000)
display('v5')
v5(1000)
display('a5')
a5(1000)
display('vp')
vp(1000)
display('ap')
ap(1000)

%please zoom the plots to view them


subplot(3,2,1);
plot(th2,v3);
title("Velocity, Link 3 Slider")

subplot(3,2,2);
plot(th2,a3);
title('Acceleration, Link 3 Slider')

subplot(3,2,3);
plot(th2,v4);
title('Velocity,Link 4')

subplot(3,2,4);
plot(th2,a4);
title('Acceleration, Link 4')

subplot(3,2,5);
plot(th2,v5);
title('Velocity, Point P')

subplot(3,2,6);
plot(th2,a5);
title('Acceleration, Point P')

