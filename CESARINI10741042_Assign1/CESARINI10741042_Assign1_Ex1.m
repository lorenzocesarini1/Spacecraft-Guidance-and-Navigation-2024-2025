% SPACECRAFT GUIDANCE AND NAVIGATION (2024-2025)
% ASSIGNMENT #1
% EXERCISE 1
% AUTHOR: LORENZO CESARINI

clc; clearvars; close all; 
set(groot, 'defaultTextInterpreter', 'latex')
set(groot, 'defaultAxesTickLabelInterpreter', 'latex')
set(groot, 'defaultLegendInterpreter','latex')

%% Point 1.1
% Constants and parameters
mu = 0.012150;     % [-]
E = -mu;           % Earth position on x axis in the Earth-Moon adimensonal frame
M = 1 - mu;        % Moon position on x axis in the Earth-Moon adimensonal frame

% Lagrangian points calculation, definition of the deerivative of the potential
dU = @(x) [x(1) - (1-mu)*(x(1)+mu)./abs((x(1)+mu)^2+x(2)^2+x(3)^2)^(3/2) - mu*(x(1)+mu-1)./abs((x(1)+mu-1)^2+x(2)^2+x(3)^2)^(3/2);
           x(2) - (1-mu)*x(2)./((x(1)+mu)^2+x(2)^2+x(3)^2)^(3/2) - mu*x(2)/((x(1)+mu-1)^2+x(2)^2+x(3)^2)^(3/2);
          -(1-mu)*x(3)./((x(1)+mu)^2+x(2)^2+x(3)^2).^(3/2) - mu*x(3)./((x(1)+mu-1)^2+x(2)^2+x(3)^2)^(3/2)];

% Fsolve, to find the zeros, so the lagrangian points 
options = optimoptions('fsolve', 'TolFun', 1e-12, 'TolX', 1e-20, 'Display', 'iter');
L1 = fsolve(dU, [0.5,0,0],options);
L2 = fsolve(dU,[1.5,0,0],options);
L3 = fsolve(dU, [-1,0,0],options);
L4 = fsolve(dU, [1,sqrt(2),0],options);
L5 = fsolve(dU, [1,-sqrt(2),0],options);

% PLOT

% Derivative function for plotting
dUdx = @(x) x - (1-mu)*(x+mu)./abs(x+mu).^3 - mu*(x+mu-1)./abs(x+mu-1).^3;
x1 = linspace(-2, -0.013, 100);
x2 = linspace(-0.011, 0.987, 100);
x3 = linspace(0.988, 2, 100);
figure;
tiledlayout(1, 2, 'TileSpacing', 'none', 'Padding', 'none');
nexttile
plot(x1, dUdx(x1), x2, dUdx(x2), x3, dUdx(x3), 'LineWidth', 2,'Color',[0.4, 0.6, 1]);
axis([-2 2 -30 30]);
hold on;
yline(0, 'LineWidth', 1.5, 'LineStyle', '--');
xline(0, 'LineWidth', 1.5, 'LineStyle', '--');

% Plot the Collinear Lagrange points 
plot(L1, dUdx(L1), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
text(L1, dUdx(L1)+0.2, ' L1', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');

plot(L2, dUdx(L2), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
text(L2+0.1, dUdx(L2)+0.09, ' L2', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');

plot(L3, dUdx(L3), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
text(L3-0.1, dUdx(L3), ' L3', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
title('Collinear Lagrange Points');
xlabel('x [-]');
ylabel('y [-]');
legend({'$\frac{dU}{dx}$'}, 'Location', 'best', 'Orientation', 'vertical');
grid on;


% Plot Trinagular Lagrange points 
nexttile;
plot(L4(1), L4(2), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
hold on
plot(L5(1), L5(2), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

title('Traingular Lagrange Points');
yline(0, 'LineWidth', 0.8, 'LineStyle', '--');
xline(0, 'LineWidth', 0.8, 'LineStyle', '--');
text(L4(1), L4(2)+0.1, ' L4', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
text(L5(1), L5(2)-0.1, ' L5', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
xlabel('x [-]');
ylabel('y [-]');
grid on;
plotCircles(E, M)
legend ('','','','','','','Earth','Moon',Orientation='vertical')


% Plotting in 3D the lagrande points
figure;
hold on;
plot3(L1(1), L1(2), L1(3), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
hL1 = text(L1(1) -0.3, L1(2)- 0.6 , L1(3), ' L1', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
draggable(hL1);  

plot3(L2(1), L2(2), L2(3), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
hL2 = text(L2(1) + 0.2, L2(2) + 0.1, L2(3), ' L2', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
draggable(hL2);  

plot3(L3(1), L3(2), L3(3), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
hL3 = text(L3(1) - 0.1, L3(2), L3(3), ' L3', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
draggable(hL3);  

plot3(L4(1), L4(2), L4(3), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
hL4 = text(L4(1), L4(2) + 0.1, L4(3), ' L4', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
draggable(hL4); 

plot3(L5(1), L5(2), L5(3), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
hL5 = text(L5(1), L5(2) - 0.6, L5(3), ' L5', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
draggable(hL5);  

title('Lagrange Points in 3D Space');
xlabel('x [-]');
ylabel('y [-]');
zlabel('z [-]');

% Plot Earth and Moon
plot3(E, 0, 0, 'bo', 'MarkerSize', 20, 'MarkerFaceColor', 'b','MarkerEdgeColor','b');
text(E, 0.1, 0.1, ' E', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');

plot3(M, 0, 0, 'mo', 'MarkerSize', 12, 'MarkerFaceColor', [0.502, 0.502, 0.502],'MarkerEdgeColor',[0.502, 0.502, 0.502]);
text(M, 0.1, 0, ' M', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');

% Plot the axes for reference (with arrows)
plot3([-2, 2], [0, 0], [0, 0], 'k--', 'LineWidth', 1.5); % X axis
plot3([0, 0], [-2, 2], [0, 0], 'k--', 'LineWidth', 1.5); % Y axis
plot3([0, 0], [0, 0], [-1, 1], 'k--', 'LineWidth', 1.5); % Z axis
quiver3(0, 0, 0, 2, 0, 0, 'k', 'LineWidth', 1.5, 'MaxHeadSize', 0.5);
quiver3(0, 0, 0, 0, 2, 0, 'k', 'LineWidth', 1.5, 'MaxHeadSize', 0.5); 
quiver3(0, 0, 0, 0, 0, 1, 'k', 'LineWidth', 1.5, 'MaxHeadSize', 0.5); 

title('Lagrange Points in 3D Space');
xlabel('x [-]');
ylabel('y [-]');
zlabel('z [-]');
view(-35, 45);  
grid on
axis([-2 2 -2 2 -1 1]);



% Display the coordinates of the Lagrange points
fprintf('\nThe Lagrange points are:\n L1=%+.10f\n L2= %+.10f\n L3= %+.10f\n L4= (%+.10f,%+.10f)\n L5= (%+.10f,%+.10f)\n', L1(1),L2(1),L3(1),L4(1),L4(2),L5(1),L5(2));

% Compute the Jacobi constant
r1=@(x,y,z)sqrt((x+mu)^2+y^2+z^2);
r2=@(x,y,z)sqrt((x+mu-1)^2+y^2+z^2);
fun=@(x,y,z)0.5*(x.^2+y.^2)+(1-mu)./r1(x,y,z)+mu./r2(x,y,z)+0.5*mu*(1-mu);
J=@(x,y,z)2*fun(x,y,z);

C1=J(L1(1),0,0);
C2=J(L2(1),0,0);
C3=J(L3(1),0,0);
C4=J(L4(1),L4(2),0);
C5=J(L5(1),L5(2),0);
fprintf('\nThe Jacobi constants are:\n C1=%+.10f\n C2= %+.10f\n C3= %+.10f\n C4= %+.10f\n C5= %+.10f \n', C1,C2,C3,C4,C5);




%% Point 1.2

% Definition of the full Jacobi Constant
J=@(x,y,z,vx,vy,vz)2*fun(x,y,z)-(vx^2+vy^2+vz^2);

% Definition of the initial guess
x0=1.068792441776;    % [-]
y0=0;                 % [-]
z0=0.071093328515;    % [-]
vx0=0;                % [-]
vy0=0.319422926485;   % [-]
vz0=0;                % [-]

% Definition of the reference Jacobi Constant
C=3.09;

% Initialization of the while loop
error = 1;    % Set to a high value not to stop at first iteration
Nmax = 200;   % Set a maximum number of iterations 
iter = 0;     % Initialize the iteration counter
tol = 1e-29;  % Set the  tolerance
tf=3; % Final time [-]

% Set the values for the first iteration
C0=J(x0,y0,z0,vx0,vy0,vz0);
xnew=[x0 y0 z0 vx0 vy0 vz0];

while abs(error)>tol && iter < Nmax

    % Perform propagation up to event time
    [xf,PHI,~, xx, ~] = propagate_STM(0,xnew',tf,mu);
    
    % Define th RHS 
    f= [ xnew(4);xnew(5);xnew(6);
          2*xnew(5)+xnew(1)-(1-mu)/((xnew(1)+mu)^2+xnew(2)^2+xnew(3)^2)^(3/2)*(xnew(1)+mu)-mu/((xnew(1)+mu-1)^2+xnew(2)^2+xnew(3)^2)^(3/2)*(xnew(1)+mu-1);
         -2*xnew(4)+xnew(2)-(1-mu)/((xnew(1)+mu)^2+xnew(2)^2+xnew(3)^2)^(3/2)*xnew(2)-mu/((xnew(1)+mu-1)^2+xnew(2)^2+xnew(3)^2)^(3/2)*xnew(2);
         -(1-mu)/((xnew(1)+mu)^2+xnew(2)^2+xnew(3)^2)^(3/2)*xnew(3)-mu/((xnew(1)+mu-1)^2+xnew(2)^2+xnew(3)^2)^(3/2)*xnew(3)];
    
    % Compute the derivative of the Jacobi costant wrt the state
    dC=[2*xnew(1) + ((2*mu + 2*xnew(1))*(mu - 1))/((mu + xnew(1))^2 + xnew(2)^2 + xnew(3)^2)^(3/2) - (mu*(2*mu + 2*xnew(1) - 2))/((mu + xnew(1) - 1)^2 + xnew(2)^2 + xnew(3)^2)^(3/2), 2*xnew(2) - (2*mu*xnew(2))/((mu + xnew(1) - 1)^2 + xnew(2)^2 + xnew(3)^2)^(3/2) + (2*xnew(2)*(mu - 1))/((mu + xnew(1))^2 + xnew(2)^2 + xnew(3)^2)^(3/2), (2*xnew(3)*(mu - 1))/((mu + xnew(1))^2 + xnew(2)^2 + xnew(3)^2)^(3/2) - (2*mu*xnew(3))/((mu + xnew(1) - 1)^2 + xnew(2)^2 + xnew(3)^2)^(3/2), -2*xnew(4), -2*xnew(5), -2*xnew(6)];

   % Compute the reduced STM
    R=[PHI(2,1),PHI(2,3),PHI(2,5),f(2);
       PHI(4,1),PHI(4,3),PHI(4,5),f(4);
       PHI(6,1),PHI(6,3),PHI(6,5),f(6);
       dC(1) dC(3) dC(5) 0];

   % Compute the new Jacobi Constant 
   C0=J(xnew(1),xnew(2),xnew(3),xnew(4),xnew(5),xnew(6));
  
   % Compute the vector containing the states which are known, and can be used to retrive the correction 
   xf_vect=[-xf(2);-xf(4);-xf(6);C-C0];
  
   % Compute the differential correction
   DELTAX=R\xf_vect;

   % Compute the error between the reference Jacobi constant and the computed one
   error=abs((C-C0));

   % Correct the state
   xnew=[xnew(1)+DELTAX(1) xnew(2) xnew(3)+DELTAX(2) xnew(4) xnew(5)+DELTAX(3) xnew(6)];

   % Correct the final time
   tf=tf+DELTAX(4);
  
   % Update iteration counter
   iter = iter+1;
      
end

% Print thee corrected initial state obtained 
disp('Corrected initial state of the halo orbit with $C$ = 3.09:');
fprintf('x: %.10f\n', xnew(1));
fprintf('y: %.10f\n', xnew(2));
fprintf('z: %.10f\n', xnew(3));
fprintf('vx: %.10f\n', xnew(4));
fprintf('vy: %.10f\n', xnew(5));
fprintf('vz: %.10f\n', xnew(6));

% Propagate foward and backward to plot the solution
[xf_f,~, xx_f, ~]   = propagate(0,xnew',tf,mu);
[xf_b,~, xx_b, ~]   = propagate(0,xnew',-tf,mu);


% Plot 3D Halo Orbit
figure
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'none');
nexttile;
plot3(xx_f(:,1),xx_f(:,2),xx_f(:,3),'LineWidth',4,'Color',[0.529, 0.808, 0.980] )
hold on
plot3(xx_b(:,1),xx_b(:,2),xx_b(:,3),'LineWidth',4,'Color',[0.529, 0.808, 0.980])
xlabel('x [-]',FontSize=14)
ylabel('y [-]',FontSize=14)
zlabel('z [-]',FontSize=14)

plot(E,0,'ro', 'MarkerSize', 25, 'MarkerFaceColor', [0, 0.4, 0.6],'MarkerEdgeColor',[0, 0.4, 0.6])
text(E-0.3,0.03,'E');
hold on 
plot(M,0,'ro', 'MarkerSize', 15, 'MarkerFaceColor', [0.502, 0.502, 0.502],'MarkerEdgeColor',[0.502, 0.502, 0.502])
text(M-0.1,0.05,'M');
 
% Plot the axes 
plot3([-mu-0.1, M+0.15], [0, 0], [0, 0], 'k--', 'LineWidth', 1.5); % X axis
plot3([0, 0], [-0.1, 0.1], [0, 0], 'k--', 'LineWidth', 1.5); % Y axis
plot3([0, 0], [0, 0], [-0.1, 0.1], 'k--', 'LineWidth', 1.5); % Z axis
grid on
quiver3(M+0.1, 0, 0, 0.1, 0, 0, 'k', 'LineWidth', 1.5, 'MaxHeadSize', 2); 
quiver3(0, 0.1, 0, 0, 0.1, 0, 'k', 'LineWidth', 1.5, 'MaxHeadSize', 2); 
quiver3(0, 0, 0.1, 0, 0, 0.1, 'k', 'LineWidth', 1.5, 'MaxHeadSize', 2);
title ('Periodic Halo Orbit with C=3.09')
legend('Halo Orbit')


% Plot foward and backword propagtion
nexttile;
plot(xx_f(:,1),xx_f(:,2),'LineWidth',4)
hold on
plot(xx_b(:,1),xx_b(:,2),'LineWidth',4)
grid on
plot (xnew(1),xnew(2),'o','MarkerSize',8,'MarkerFaceColor',[0 0 0],'MarkerEdgeColor',[0 0 0])
yline(0,'LineStyle','--','LineWidth',2)
legend('Foward propagtion','Backward propagtion','Initial Point')
title ('Periodic Halo Orbit propagtion with C=3.09')
xlabel('x [-]')
ylabel('y [-]')




%% Point 1.3

% Set the vector of reference Jacobi constants
C_vect=3.09:-0.01:3.04;

% Initalize the initial value
xnew_matrix=ones(length(C_vect),6);
xnew=[x0 y0 z0 vx0 vy0 vz0];

% Set specific colour for the different Halo orbits
colors = [0.9, 0.1, 0.1; 0.1, 0.1, 0.9; 0.1, 0.7, 0.3; 0.9, 0.7, 0.1; 0.7, 0.1, 0.7; 0.1, 0.7, 0.7];
figure;

% Loop to solve for each Jacobi constant
for i=1:length(C_vect)
     C=C_vect(i); % Set at each iteration the value of the refernce Jacobi constant
     error = 1;   % Set to a high value not to stop at first iteration
     Nmax = 200;  % Set the maximum number of iteration
     iter = 0;    % Initialize the iteration counter

    while abs(error)>tol && iter < Nmax

    % Perform propagation up to event time
    [xf,PHI,~, xx, ~] = propagate_STM(0,xnew',tf,mu);
    
    % Define th RHS 
    f= [ xnew(4);xnew(5);xnew(6);
          2*xnew(5)+xnew(1)-(1-mu)/((xnew(1)+mu)^2+xnew(2)^2+xnew(3)^2)^(3/2)*(xnew(1)+mu)-mu/((xnew(1)+mu-1)^2+xnew(2)^2+xnew(3)^2)^(3/2)*(xnew(1)+mu-1);
         -2*xnew(4)+xnew(2)-(1-mu)/((xnew(1)+mu)^2+xnew(2)^2+xnew(3)^2)^(3/2)*xnew(2)-mu/((xnew(1)+mu-1)^2+xnew(2)^2+xnew(3)^2)^(3/2)*xnew(2);
         -(1-mu)/((xnew(1)+mu)^2+xnew(2)^2+xnew(3)^2)^(3/2)*xnew(3)-mu/((xnew(1)+mu-1)^2+xnew(2)^2+xnew(3)^2)^(3/2)*xnew(3)];
    
    % Compute the derivative of the Jacobi costant wrt the state
    dC=[2*xnew(1) + ((2*mu + 2*xnew(1))*(mu - 1))/((mu + xnew(1))^2 + xnew(2)^2 + xnew(3)^2)^(3/2) - (mu*(2*mu + 2*xnew(1) - 2))/((mu + xnew(1) - 1)^2 + xnew(2)^2 + xnew(3)^2)^(3/2), 2*xnew(2) - (2*mu*xnew(2))/((mu + xnew(1) - 1)^2 + xnew(2)^2 + xnew(3)^2)^(3/2) + (2*xnew(2)*(mu - 1))/((mu + xnew(1))^2 + xnew(2)^2 + xnew(3)^2)^(3/2), (2*xnew(3)*(mu - 1))/((mu + xnew(1))^2 + xnew(2)^2 + xnew(3)^2)^(3/2) - (2*mu*xnew(3))/((mu + xnew(1) - 1)^2 + xnew(2)^2 + xnew(3)^2)^(3/2), -2*xnew(4), -2*xnew(5), -2*xnew(6)];

   % Compute the reduced STM
    R=[PHI(2,1),PHI(2,3),PHI(2,5),f(2);
       PHI(4,1),PHI(4,3),PHI(4,5),f(4);
       PHI(6,1),PHI(6,3),PHI(6,5),f(6);
       dC(1) dC(3) dC(5) 0];

   % Compute the new Jacobi Constant 
   C0=J(xnew(1),xnew(2),xnew(3),xnew(4),xnew(5),xnew(6));
  
   % Compute the vector containing the states which are known, and can be used to retrive the correction 
   xf_vect=[-xf(2);-xf(4);-xf(6);C-C0];
  
   % Compute the differential correction
   DELTAX=R\xf_vect;

   % Compute the error between the reference Jacobi constant and the computed one
   error=abs((C-C0));

   % Correct the state
   xnew=[xnew(1)+DELTAX(1) xnew(2) xnew(3)+DELTAX(2) xnew(4) xnew(5)+DELTAX(3) xnew(6)];

   % Correct the final time
   tf=tf+DELTAX(4);
  
   % Update iteration counter
   iter = iter+1;
   
   end


% Propagate foward and backward to plot the solution 
[xf_family,~, xx_f, ~]   = propagate(0,xnew',tf,mu);
[xf_family_b,~, xx_b, ~]   = propagate(0,xnew',-tf,mu);

% Plot the Halo orbit
hold on
plot3(xx_f(:,1),xx_f(:,2),xx_f(:,3),'LineWidth',4,'Color',colors(i,:))
plot3(xx_b(:,1),xx_b(:,2),xx_b(:,3),'LineWidth',4,'Color',colors(i,:))


end

% Define the legend for the plot
legend('C=3.09','','C=3.08','','C=3.07','','C=3.06','','C=3.05','','C=3.04')

% Complete the plot with the L2, Earth and Moon
plot3(L2(1), L2(2), L2(3), 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'r','MarkerEdgeColor','r','HandleVisibility','off');
text(L2(1) - 0.01, L2(2), L2(3), ' L2', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
hold on 
plot(M,0,'ro', 'MarkerSize', 15, 'MarkerFaceColor', [0.502, 0.502, 0.502],'MarkerEdgeColor',[0.502, 0.502, 0.502],'HandleVisibility','off')
text(M-0.02,0,'M');
xlabel('x [-]',FontSize=14)
ylabel('y [-]',FontSize=14)
zlabel('z [-]',FontSize=14)
% Plot the axes for reference 
plot3([M, M+0.2], [0, 0], [0, 0], 'k--', 'LineWidth', 1.5,'HandleVisibility','off');
quiver3(M+0.13, 0, 0, 0.1, 0, 0, 'k', 'LineWidth', 1.5, 'MaxHeadSize', 2,'HandleVisibility','off'); 
title ('Periodic Halo Orbit for $C\in[3.04;3.09]$')
grid on
view(-22,18)

% Print the corrected initial state 
disp('Corrected initial state of the halo orbit with $C$ = 3.04:');
fprintf('x: %.10f\n', xnew(1));
fprintf('y: %.10f\n', xnew(2));
fprintf('z: %.10f\n', xnew(3));
fprintf('vx: %.10f\n', xnew(4));
fprintf('vy: %.10f\n', xnew(5));
fprintf('vz: %.10f\n', xnew(6));



%% FUNCTIONS

function [xf,PHIf,tf, xx, tt]  = propagate_STM(t0,x0,tf,mu,varargin)
% -------------------------------------------------------------------------
% Propagate the state vector and STM for a system using the CR3BP dynamics 
% over the specified time span.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [xf, PHIf, tf, xx, tt] = propagate_STM(t0, x0, tf, mu, varargin)
% -------------------------------------------------------------------------
% INPUT:
%  t0           [1x1]   Initial time [s]
%  x0           [4x1]   Initial state vector [x, y, vx, vy] [km, km/s]
%  tf           [1x1]   Final time [s]
%  mu           [1x1]   Mass paramter [-]
%  varargin     [optional] Event flag (optional), if true events are enabled (default: true)
% -------------------------------------------------------------------------
% OUTPUT:
%  xf           [4x1]   Final state vector at time tf [x, y, vx, vy] [km, km/s]
%  PHIf         [4x4]   State Transition Matrix at time tf
%  tf           [1x1]   Final time [s]
%  xx           [Nx4]   State vectors at each integration step [x, y, vx, vy] [km, km/s]
%  tt           [Nx1]   Time vector [s]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------


    if nargin>4
        evtFlag=varargin{1};
    else
        evtFlag=true;
    end

    % Define time of flight
    tof = tf - t0;

    % Initialize State Transition Matrix at t0
    Phi0 = eye(6);

    % Append to initial conditions the conditions for the STM
    x0Phi0 = [x0; Phi0(:)];
    
    % Perform integration
    options_STM = odeset('reltol', 1e-12, 'abstol', 1e-12,'Events',@(x,y) x_axis_crossing(x,y,evtFlag));
    [tt, xx] = ode78(@(t,x) xyzCR3BP_STM(t,x,mu), [0 tof], x0Phi0, options_STM);
    
    % Extract state vector and State Transition Matrix
    xf = xx(end,1:6)';
    PHIf = reshape(xx(end,7:end),6,6);
    tf = tt(end);

end

function [dxdt] = xyzCR3BP_STM(~,xx, mu)
% -------------------------------------------------------------------------
% Computes the right-hand side of the state and STM for the CRTBP.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [dxdt] = xyzCR3BP_STM(~, xx, mu)
% -------------------------------------------------------------------------
% INPUT:
%   ~    [1x1]   Time variable (not used) [s]
%   xx   [42x1]  State vector containing:
%                - Position (x, y, z)
%                - Velocity (vx, vy, vz)
%                - STM (6x6)
%   mu   [1x1]   Mass paramter [-]
% -------------------------------------------------------------------------
% OUTPUT:
%   dxdt [42x1]  Derivative of the state vector and the STM
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Extract variables
    x  = xx(1);
    y  = xx(2);
    z  = xx(3);
    vx = xx(4);
    vy = xx(5);
    vz = xx(6);

    % Put PHI in matrix form
    Phi = reshape(xx(7:end),6,6);

    % Compute distances from bodies 1 and 2
    r1 = sqrt((x + mu)^2 + y^2+z^2);
    r2 = sqrt((x + mu - 1)^2 + y^2+z^2);

    % Compute derivative of the potential
    dUdx = x - (1-mu)/r1^3*(mu+x) + mu/r2^3*(1-mu-x);
    dUdy = y - (1-mu)/r1^3*y - mu/r2^3*y;
    dUdz = -(1-mu)/r1^3*z - mu/r2^3*z;



    % Assemble the matrix A(t)=dfdx 4x4 matrix
    dfdx = [  zeros(3), eye(3);
            (mu - 1)/((mu + x)^2 + y^2 + z^2)^(3/2) - mu/((mu + x - 1)^2 + y^2 + z^2)^(3/2) + (3*mu*(2*mu + 2*x - 2)*(mu + x - 1))/(2*((mu + x - 1)^2 + y^2 + z^2)^(5/2)) - (3*(2*mu + 2*x)*(mu + x)*(mu - 1))/(2*((mu + x)^2 + y^2 + z^2)^(5/2)) + 1, (3*mu*y*(mu + x - 1))/((mu + x - 1)^2 + y^2 + z^2)^(5/2) - (3*y*(mu + x)*(mu - 1))/((mu + x)^2 + y^2 + z^2)^(5/2), (3*mu*z*(mu + x - 1))/((mu + x - 1)^2 + y^2 + z^2)^(5/2) - (3*z*(mu + x)*(mu - 1))/((mu + x)^2 + y^2 + z^2)^(5/2),  0, 2, 0;                                                                                                     
            (3*mu*y*(2*mu + 2*x - 2))/(2*((mu + x - 1)^2 + y^2 + z^2)^(5/2)) - (3*y*(2*mu + 2*x)*(mu - 1))/(2*((mu + x)^2 + y^2 + z^2)^(5/2)), (mu - 1)/((mu + x)^2 + y^2 + z^2)^(3/2) - mu/((mu + x - 1)^2 + y^2 + z^2)^(3/2) - (3*y^2*(mu - 1))/((mu + x)^2 + y^2 + z^2)^(5/2) + (3*mu*y^2)/((mu + x - 1)^2 + y^2 + z^2)^(5/2) + 1,  (3*mu*y*z)/((mu + x - 1)^2 + y^2 + z^2)^(5/2) - (3*y*z*(mu - 1))/((mu + x)^2 + y^2 + z^2)^(5/2), -2, 0, 0;
            (3*mu*z*(2*mu + 2*x - 2))/(2*((mu + x - 1)^2 + y^2 + z^2)^(5/2)) - (3*z*(2*mu + 2*x)*(mu - 1))/(2*((mu + x)^2 + y^2 + z^2)^(5/2)), (3*mu*y*z)/((mu + x - 1)^2 + y^2 + z^2)^(5/2) - (3*y*z*(mu - 1))/((mu + x)^2 + y^2 + z^2)^(5/2), (mu - 1)/((mu + x)^2 + y^2 + z^2)^(3/2) - mu/((mu + x - 1)^2 + y^2 + z^2)^(3/2) - (3*z^2*(mu - 1))/((mu + x)^2 + y^2 + z^2)^(5/2) + (3*mu*z^2)/((mu + x - 1)^2 + y^2 + z^2)^(5/2),  0, 0, 0];
 
    % Compute the derivative of the STM
    Phidot = dfdx*Phi;

    % Assemble right-hand side
    dxdt = zeros(42,1);
    dxdt(1:3) = xx(4:6);
    dxdt(4)   = dUdx + 2*vy;
    dxdt(5)   = dUdy - 2*vx;
    dxdt(6)   = dUdz;
    dxdt(7:end) = Phidot(:);
    
end

function [value, isterminal, direction] = x_axis_crossing(~, y, isTerminal)
% -------------------------------------------------------------------------
% Event function to detect the crossing of the x-axis (y = 0) in an 
% ODE integration.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [value, isterminal, direction] = x_axis_crossing(~, y, isTerminal)
% -------------------------------------------------------------------------
% INPUT:
%   ~          [1x1]    Time (not used)
%   y          [Nx1]    State vector (y(2) is the y-coordinate)
%   isTerminal [1x1]    Flag to determine if integration stops at the event
% -------------------------------------------------------------------------
% OUTPUT:
%   value      [1x1]    Value of the event function 
%   isterminal [1x1]    Flag indicating if the integration stops (1: stop, 0: continue)
%   direction  [1x1]    Direction of crossing (0: any direction)
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Define event function
    value = y(2);             % Detect y = 0 (crossing the x-axis)
    isterminal = isTerminal;  
    direction = 0;            
end

function dxdt = CRTBP_RHS(~, xx, mu)
% -------------------------------------------------------------------------
% Compute the right-hand side vector for the differential equations 
% governing motion in the CRTBP.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [RHS_vect] = RHS(t, xx, mu)
% -------------------------------------------------------------------------
% INPUT:
%  t        [1x1]               Time [s]
%  xx       [4x1]               State vector [x, y, vx, vy] [km, km/s]
%  mu       [1x1]               Mass Paramter [-]
% -------------------------------------------------------------------------
% OUTPUT:
%  dxdt [4x1]               Right-hand side vector of the differential equations
%                               [vx, vy, ax, ay] [km/s, km/s, km/s^2, km/s^2]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------
    % Extract variables
    x  = xx(1);
    y  = xx(2);
    z  = xx(3);
    vx = xx(4);
    vy = xx(5);
    vz = xx(6);


    % Compute distances from bodies 1 and 2
    r1 = sqrt((x + mu)^2 + y^2+z^2);
    r2 = sqrt((x + mu - 1)^2 + y^2+z^2);

    % Compute derivative of the potential
    dUdx = x - (1-mu)/r1^3*(mu+x) + mu/r2^3*(1-mu-x);
    dUdy = y - (1-mu)/r1^3*y - mu/r2^3*y;
    dUdz = -(1-mu)/r1^3*z - mu/r2^3*z;

    % Assemble right-hand side
    dxdt = zeros(6,1);
    dxdt(1:3) = xx(4:6);
    dxdt(4)   = dUdx + 2*vy;
    dxdt(5)   = dUdy - 2*vx;
    dxdt(6)   = dUdz;

end

function [xf, tf, xx, tt] = propagate(t0, x0, tf, mu, varargin)
% -------------------------------------------------------------------------
% Propagate the state vector for a system using the differential equations 
% governing the dynamics of the CRTBP over the specified time span.
% -------------------------------------------------------------------------
% PROTOTYPE:
% [xf, tf, xx, tt] = propagate(t0, x0, tf, mu, varargin)
% -------------------------------------------------------------------------
% INPUT:
%  t0           [1x1]   Initial time [s]
%  x0           [4x1]   Initial state vector [x, y, vx, vy] [km, km/s]
%  tf           [1x1]   Final time [s]
%  mu           [1x1]   Mass paramter [-]
%  varargin     [optional] Event flag (optional), if true events are enabled (default: true)
% -------------------------------------------------------------------------
% OUTPUT:
%  xf           [4x1]   Final state vector at time tf [x, y, vx, vy] [km, km/s]
%  tf           [1x1]   Final time [s]
%  xx           [Nx4]   State vectors at each integration step [x, y, vx, vy] [km, km/s]
%  tt           [Nx1]   Time vector [s]
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------
    if nargin>4
        evtFlag=varargin{1};
    else
        evtFlag=true;
    end
    
    % Perform the integration
    tof = tf - t0;
    options = odeset('reltol', 1e-12, 'abstol', 1e-12,'Events',@(x,y) x_axis_crossing(x,y,evtFlag));
    [tt, xx] = ode78(@(t, x) CRTBP_RHS(t, x, mu), [0 tof], x0, options);     

    % Extract the final state vector and final time
    xf = xx(end, 1:4)'; 
    tf = tt(end);  

end

function plotCircles(E, M)
% -------------------------------------------------------------------------
% plotCircles - Plots circles centered around the Earth and the Moon, and
%               marks their respective positions on the x-y plane.
% -------------------------------------------------------------------------
% PROTOTYPE:
% plotCircles(E, M)
% -------------------------------------------------------------------------
% INPUT:
%   E       [1x1]    X-coordinate of Earth's position [-]
%   M       [1x1]    X-coordinate of Moon's position [-]
% -------------------------------------------------------------------------
% OUTPUT:
%   None (produces a plot)
% -------------------------------------------------------------------------
% CONTRIBUTORS:
% Lorenzo Cesarini
% -------------------------------------------------------------------------

    % Define constants
    y_c = 0;                % Y-coordinate of the circle centers (assumes x-y plane motion)
    radius = 1;             % Radius of the circles
    theta = linspace(0, 2*pi, 1000); % Array of angles for plotting the circles

    % Compute coordinates for the Earth-centered circle
    x1 = E + radius * cos(theta);  
    y1 = y_c + radius * sin(theta); 

    % Compute coordinates for the Moon-centered circle
    x2 = M + radius * cos(theta);  
    y2 = y_c + radius * sin(theta); 

    % Plot Earth-centered circle 
    plot(x1, y1, 'LineStyle', '--', 'LineWidth', 3, 'Color', [174/255, 198/255, 207/255]); 
    hold on;

    % Plot Moon-centered circle 
    plot(x2, y2, 'LineStyle', '--', 'LineWidth', 3, 'Color', [255/255, 182/255, 193/255]); 

    % Plot Earth position
    plot(E, 0, 'o', 'MarkerSize', 15, 'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b'); 

    % Plot Moon position
    plot(M, 0, 'o', 'MarkerSize', 9, 'MarkerFaceColor', [0.502, 0.502, 0.502], 'MarkerEdgeColor', [0.502, 0.502, 0.502]); 

    yline(0, 'LineWidth', 0.8, 'LineStyle', '--');
    xline(0, 'LineWidth', 0.8, 'LineStyle', '--'); 
    grid on;      
    axis equal;    
    hold off;

end
