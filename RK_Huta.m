%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                           %%%
% Date    : 09.02.2026                                             %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com             %%%
%------------------------------------------------------------------
% Affiliation:                                                     %%%
%   Endre Kovács — University of Miskolc,                          %%%
%                  Institute of Physics and Electrical Engineering %%%
%                                                                  %%%
%   Mahmoud Saleh — Technical University of Munich (TUM),          %%%
%                     TUM School of Life Sciences,                 %%%
%                     BioPAT and Digitalization Group              %%%
%******************************************************************
%%%                   Runge-Kutta Huta Scheme                   %%%
%%%                    (7-stages (6th order))                   %%%
%******************************************************************
% Description:
%
% This script implements a 7-stage fixed-step Runge-Kutta scheme
% (Huta method) to solve systems of ordinary differential
% equations (ODEs)
%
% Coefficients (a, b, c) are taken from:
% "Numerical Methods for Ordinary Differential Equations"
% Author: J. C. Butcher
% First published: 7 March 2008
% Chapter 3, Methods of order 6
%
%%% End of Section 0
%% Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
%%%                        Import Data                          %%%
%******************************************************************

if numel(dbstack) <= 1
    clc;
end
close all;

disp('Start Runge_Kutta Hutar')
load DataForNumericalMethods
load myFile


%******************************************************************
%%% 📊 Memory Allocation                                       %%%
%******************************************************************

dt_values = zeros(Mh,1);          % Time step sizes
MaxError  = zeros(Mh,1);          % Max error at each refinement
RelativeMaxError = zeros(Mh,1);   % Max error relative to change of anal. sol.
RunTime   = zeros(Mh,1);          % Runtime tracking
Tsim = tfin - t0;                 % Total simulation time interval

U  = zeros(N,1);                  % Solution vector

%%% End of Section 1
%% Section 2: Runge-Kutta Cooper_Verner Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
%%% 📲 Call ButcherTableau                                     %%%
%******************************************************************

% INPUT:
%   SchemeName          - Name of the selected Runge–Kutta method
%
% OUTPUT:
%   a                   - Matrix of stage coefficients
%   b                   - Weight vector used to advance the solution
%   c                   - Vector of normalized stage time locations
%
% The returned coefficients define the complete Butcher tableau
% of the chosen Runge–Kutta scheme and are used to construct the
% intermediate stages and the final time-step update.

SchemeName = 'RK_Huta';
[a, b, c] = ButcherTableau(SchemeName);
Mh = Mh - 4;


%******************************************************************
%%%         Loop Over Different Time Step Sizes (Mh Cases)       %%%
%******************************************************************

for ih=1:1:Mh    % Mh: Number of time step sizes

    %========================================================
    % Preliminary calculations prior to applying the scheme
    %========================================================

    dt = (Tsim)/(2^(ih - 1));  % Time step for current refinement
    dt_values(ih, 1) = dt;

    fprintf('⏳ CLQ Scheme: Time step iteration %d out of %d\n', ih, Mh);

    time = 0;     % Physical time
    U    = U0;    % Unknown Function in Nagumo Equation

    Kappa = sqrt(4 * Beta * (1 + Delta));
    Sigma = (Kappa * Delta) / (4 * (1 + Delta));
    v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));


    %========================================================
    % Apply Runge-Kutta  time-stepping scheme
    %========================================================

    tic    % Start timer for this time-step simulation

    while(time < Tsim)

        % ----------------------------------------------------
        %   Adjust Time Step to Avoid Overshoot
        % ----------------------------------------------------

        if((Tsim - time) <= dt)

            dt = min(dt, Tsim-time);
        end

        % ----------------------------------------------------
        %  📲 Call RKSlopeEvaluation
        % ----------------------------------------------------
        % INPUT:
        %   time + c(i)        - Intermediate time level of stage i
        %   U + Σ a(i,j) k_j   - Approximate solution at stage i,
        %                        constructed as a linear combination
        %                        of previously computed stage increments
        %   M1                 - System matrix of the ODE.
        %   Beta, Gamma, Delta- Reaction parameters in Nagumo Equation
        %
        % OUTPUT:
        %   k_i               - Scaled stage increment (Δt · RHS)
        %
        % Each k_i represents the contribution of stage i to the
        % Runge–Kutta update, evaluated using the Butcher tableau
        % coefficients (a, c). These stage values are later combined
        % using the weights b_i to advance the solution in time.

        k1 = dt * RKSlopeEvaluation(time + c(1), U, M1, x0, Node, Border,Beta, Gamma, Delta);

        k2 = dt * RKSlopeEvaluation(time + c(2), ...
            U + a(2,1)*k1, M1, x0, Node, Border,Beta, Gamma, Delta);

        k3 = dt * RKSlopeEvaluation(time + c(3), ...
            U + a(3,1)*k1 + a(3,2)*k2, M1, x0, Node, Border,Beta, Gamma, Delta);

        k4 = dt * RKSlopeEvaluation(time + c(4), ...
            U + a(4,1)*k1 + a(4,2)*k2 + a(4,3)*k3, M1, x0, Node, Border,Beta, Gamma, Delta);

        k5 = dt * RKSlopeEvaluation(time + c(5), ...
            U + a(5,1)*k1 + a(5,2)*k2 + a(5,3)*k3 + a(5,4)*k4, M1, x0, Node, Border,Beta, Gamma, Delta);

        k6 = dt * RKSlopeEvaluation(time + c(6), ...
            U + a(6,1)*k1 + a(6,2)*k2 + a(6,3)*k3 + a(6,4)*k4 + a(6,5)*k5, M1, x0, Node, Border,Beta, Gamma, Delta);

        k7 = dt * RKSlopeEvaluation(time + c(7), ...
            U + a(7,1)*k1 + a(7,2)*k2 + a(7,3)*k3 + a(7,4)*k4 + a(7,5)*k5 + a(7,6)*k6, M1, x0, Node, Border,Beta, Gamma, Delta);


        % ----------------------------------------------------
        % Apply RK formula
        % ----------------------------------------------------

        U = U + b(1)*k1 + b(2)*k2 + b(3)*k3 + b(4)*k4 + b(5)*k5 + b(6)*k6 + b(7)*k7;

        time = time + dt; % time increment

        % ----------------------------------------------------
        % 🔒 Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);

            U(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                (x_i - v * (time) - x0))))^(1 / Delta);

        end

    end

    RunTime(ih) = toc;  % Record elapsed time for this simulation

    MaxError(ih, 1) = max(abs(U - BenchMarkSolution));
    RelativeMaxError(ih, 1) = MaxError(ih, 1) / max(abs(BenchMarkSolution - U0));

end

save RK_Huta
disp('End Runge-Kutta CHuta')


figure(1)

plot(dt_values(:),MaxError(:),':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca,'xScale','log')
set(gca,'yScale','log')
grid on
