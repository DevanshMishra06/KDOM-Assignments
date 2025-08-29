clc;
clearvars;
load("torqueQ2.mat");
load("torqueQ1.mat");

w = 356.05;

%average moments
Tq1_avg = ((2*pi/721)*(T12exp(1) + 2*sum(T12exp(2:720)) + T12exp(721)))/(4*pi)
Tq2_avg = ((2*pi/721)*(Texp(1) + 2*sum(Texp(2:720)) + Texp(721)))/(4*pi)

% avg energy
E_q1 = Tq1_avg*4*pi
E_q2 = Tq2_avg*4*pi

%plotting to find the points of intersection
t1 = linspace(0, 4*pi/w, 721);

figure 
plot(t1, T12exp)
hold on
line([0, t1(721)],[Tq1_avg, Tq1_avg])
axis([ 0 0.036 -300 600])

figure 
plot(t1, Texp)
hold on
line([0, t1(721)],[Tq2_avg, Tq2_avg])
axis([ 0 0.036 -300 600])

%using the points of intersection, finding the range of angles to integrate for KE_max, KE_min
%for Q1
KE_max_begin_1 = 0;
KE_max_end_1 = 0.002549*w*180/pi; %gives that KE max ends at theta = 52
KE_min_begin_1 = KE_max_end_1;
KE_min_end_1 = 0.033284*w*180/pi; %gives KE min ends at theta = 679

%for Q2
KE_max_begin_2 = 0.000294115*w*180/pi;  %gives that KE max starts at theta = 6
KE_max_end_2 = 0.00828425*w*180/pi; %gives that KE max ends at theta = 169
KE_min_begin_2 = KE_max_end_2;
KE_min_end_2 = 0.0140685*w*180/pi; %gives KE min ends at theta = 287

%calculating the change in kinetic energy fluctuations
%Q1
T1_max = T12exp(1:52)-Tq1_avg; 
T1_min = Tq1_avg - T12exp(52:679);
delta_KE_Q1 = 2*pi/721*(T1_max(1) + 2*sum(T1_max(2:51)) + T1_max(52))+2*pi/721*(T1_min(1) + 2*sum(T1_min(2:627)) + T1_min(628))

%Q2
T2_max = Texp(6:169) - Tq2_avg;
T2_min = Tq2_avg - Texp(169:287);
delta_KE_Q2 = 2*pi/721*(T2_max(1) + 2*sum(T2_max(2:163)) + T2_max(164))+2*pi/721*(T2_min(1) + 2*sum(T2_min(2:118)) + T2_min(119))

%designing the flywheel

k = 0.005;
stress = 1500*(10^6);
density = 7500;

%Q1
If_1 = delta_KE_Q1/(w*w*k)
Rm_1 = (stress/(density*w*w*1.005*1.005))^0.5
Mass_1 = (density*w*w*1.005*1.005)*If_1/stress

%Q2
If_2 = delta_KE_Q2/(w*w*k)
Rm_2 = (stress/(density*w*w*1.005*1.005))^0.5
Mass_2 = (density*w*w*1.005*1.005)*If_2/stress


