% Define Link Lengths
clear;
l1=81;
l2=81;
l3=48;
l4=100;
l5=81;
l6=81;
l7=48;
l8=100;
h=100;

% Define Thetas 

T2=50:130;
T1=zeros(size(T2));
T3=zeros(size(T2));
T4=zeros(size(T2));
T5=zeros(size(T2));
T6=zeros(size(T2));
T7=zeros(size(T2));
T8=zeros(size(T2));

for i = 1:length(T2)
    r1=81;r2=81;r3=48;r4=100;
    r6=r1;r5=r2;r7=r3;r8=r4;
    t2=T2(i);
    t1=0;t6=t1;t5=t2;t4=90-i;t3=-30;t7=180-i;t8=40-i;

    % Defining delta thetas
    dt3=1;dt4=1;dt7=1;dt8=1;
    count=0;

    % Define tolerance for convergence
    tol = 0.0001;
        count =0;
     % Iteratively solve for t3 and t4 until convergence using Newton rapson method  
        while abs(dt3)>tol || abs(dt4)>tol || abs(dt7)>tol || abs(dt8)>tol
            
            % Define the system of equations
            e1 = r1*cosd(t1) + r2*cosd(t2) - r4*cosd(t4) - r3*cosd(t3); % Equation 1
            e2 = r1*sind(t1) + r2*sind(t2) - r4*sind(t4) - r3*sind(t3); % Equation 2
            e3 = r6*cosd(t6) + r5*cosd(t5) - r7*cosd(t7) - r8*cosd(t8); % Equation 3
            e4 = r6*sind(t6) + r5*sind(t5) - r7*sind(t7) - r8*sind(t8); % Equation 4   
    
            % Calculate the partial derivatives of e1, e2, e3 and e4 
            df1_dt3 = r3*sind(t3); % Partial derivative of e1 with respect to theta_3
            df1_dt4 = r4*sind(t4); % Partial derivative of e1 with respect to theta_4
    
            df2_dt3 = -r3*cosd(t3); % Partial derivative of e2 with respect to theta_3
            df2_dt4 = -r4*cosd(t4); % Partial derivative of e2 with respect to theta_4
    
            df3_dt7 = r7*sind(t7); % Partial derivative of e3 with respect to theta_7
            df3_dt8 = r8*sind(t8); % Partial derivative of e3 with respect to theta_8
    
            df4_dt7 = -r7*cosd(t7); % Partial derivative of e4 with respect to theta_7
            df4_dt8 = -r8*cosd(t8); % Partial derivative of e4 with respect to theta_8
    
            % Create the Jacobian matrix
            J1 = [df1_dt3, df1_dt4; 
                df2_dt3, df2_dt4;];

            B1=[-e1;-e2;];
            X1=inv(J1)*B1;
            dt3=X1(1);
            dt4=X1(2);

            % Create the Jacobian matrix
            J2 = [df3_dt7, df3_dt8;
                df4_dt7, df4_dt8;];

            B2=[-e3;-e4;];
            X2=inv(J2)*B2;
            dt7=X2(1);
            dt8=X2(2);
            
            % Update variables
            t3=t3+dt3;
            t4=t4+dt4;
            t7=t7+dt7;
            t8=t8+dt8;

            count=count+1;
    % Break the loop if it doesn't converge
            if count>1000
                break;
            end
        end
        
    T3(i)=t3;
    T4(i)=t4;
    T7(i)=t7;
    T8(i)=t8;
end
disp(count)
Temp3 = fliplr(T3);
Temp4 = fliplr(T4);
Temp7 = fliplr(T7);
Temp8 = fliplr(T8);

% Define coordinates of links %

while true
    for i = 1:length(T2)
    
    O2x(i) = 0;
    O2y(i) = 0;
    
    O4x(i) = l1;
    O4y(i) = 0;
    
    Ax(i) = l1 + l2 .* cosd(T2(i));
    Ay(i) = l2 .* sind(T2(i));
    
    Bx(i) = l4 .* cosd(T4(i));
    By(i) = l4 .* sind(T4(i));
    
    Cx(i) = l4 .* cosd(T4(i) + 90);
    Cy(i) = l4 .* sind(T4(i) + 90);
    
    Dx(i) = Cx(i) + l7 .* cosd(T7(i) - 90);
    Dy(i) = Cy(i) + l7 .* sind(T7(i) - 90);
    
    Ex(i) = Dx(i) + l7 .* cosd(T7(i));
    Ey(i) = Dy(i) + l7 .* sind(T7(i));
    
    Fx(i) = Ex(i) + l8 .* cosd(T8(i));
    Fy(i) = Ey(i) + l8 .* sind(T8(i));
    
    Gx(i) = Fx(i) + l8 .* cosd(T8(i) - 90);
    Gy(i) = Fy(i) + l8 .* sind(T8(i) - 90);
    
    Hx(i) = Dx(i) + l1;
    Hy(i) = Dy(i);
    
    Jx(i) = Dx(i);
    Jy(i) = Dy(i) + h;
    
    Ix(i) = Jx(i) + l1;
    Iy(i) = Jy(i);
    
    axis equal;
    axis manual;
    xlim([-150, 150]); % Set the x-axis limits
    ylim([-100, 150]); % Set the y-axis limits
    
    plot( [O2x(i) O4x(i)], [O2y(i) O4y(i)], [O4x(i) Ax(i)], [O4y(i) Ay(i)], ...
          [Ax(i) Bx(i)], [Ay(i) By(i)], [O2x(i) Bx(i)], [O2y(i) By(i)], ...
          [Ax(i) Gx(i)], [Ay(i) Gy(i)], [Gx(i) Fx(i)], [Gy(i) Fy(i)], [Fx(i) Hx(i)], ...
          [Fy(i) Hy(i)], [Fx(i) Ex(i)], [Fy(i) Ey(i)], [Ex(i) Dx(i)], [Ey(i) Dy(i)], ...
          [Dx(i) Cx(i)], [Dy(i) Cy(i)], [O2x(i) Cx(i)], [O2y(i) Cy(i)], ...
          [Jx(i) Dx(i)], [Jy(i) Dy(i)], [Hx(i) Ix(i)], [Hy(i) Iy(i)], [Jx(i) Ix(i)], ...
          [Jy(i) Iy(i)], 'LineWidth', 3 )
    
    axis equal;
    axis manual;
    xlim([-150, 150]); % Set the x-axis limits
    ylim([0, 150]); % Set the y-axis limits

    drawnow;
    grid on;


    end 

end





