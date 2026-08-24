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
%%%              Runge–Kutta Cooper–Verner Scheme               %%%
%%%                 (11-stages, 8th-order)                      %%%
%******************************************************************
% Description:
%
% This script implements an 11-stage fixed-step explicit
% Runge–Kutta method of 8th order accuracy (Cooper–Verner)
% for solving systems of ordinary differential equations (ODEs).
%
% The scheme is well-suited for high-accuracy time integration
% and is commonly used as a reference explicit RK method.
%
% Coefficients (a, b, c) are taken from:
% "Numerical Methods for Ordinary Differential Equations"
% Author: J. C. Butcher
% First published: 7 March 2008
% Chapter 3, Table 3.27 (I)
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

disp('Start Runge_Kutta_Cooper_Verner')
load DataForNumericalMethods
load myFile

%******************************************************************
%%% 📊 Memory Allocation                                       %%%
%******************************************************************

Tsim = tfin - t0;                 % Total simulation time interval

dt_values = zeros(Mh,1);          % Time step sizes
MaxError  = zeros(Mh,1);          % Max error per refinement
RelativeMaxError = zeros(Mh, 1);  % Max error relative to change of anal. sol.
RunTime   = zeros(Mh,1);          % Runtime tracking

U = zeros(N,1);                   % Solution vector

%%% End of Section 1
%% Section 2: Runge–Kutta Cooper–Verner Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
%%% 📲 Call ButcherTableau                                     %%%
%******************************************************************
% INPUT:
%   SchemeName          - Name of the selected Runge–Kutta method
%
% OUTPUT:
%   a                   - Matrix of stage coefficients a(i,j)
%   b                   - Weight vector for final solution update
%   c                   - Vector of normalized stage time locations
%
% The returned coefficients fully define the Butcher tableau
% of the Cooper–Verner Runge–Kutta scheme and are used to
% construct all intermediate stages and the final update.

SchemeName = 'RK_Cooper_Verner';
[a, b, c] = ButcherTableau(SchemeName);



%******************************************************************
%%%         Loop Over Different Time Step Sizes (Mh Cases)       %%%
%******************************************************************

for ih = 1:1:Mh    % Mh: Number of time step sizes

    %========================================================
    % Preliminary calculations prior to applying the scheme
    %========================================================

    dt = Tsim / (2^(ih - 1));     % Time step for current refinement
    dt_values(ih,1) = dt;

    fprintf('⏳ Cooper–Verner: Time step iteration %d of %d\n', ih, Mh);

    time = 0;     % Physical time
    U    = U0;    % Unknown Function in Nagumo Equation

    Kappa = sqrt(4 * Beta * (1 + Delta));
    Sigma = (Kappa * Delta) / (4 * (1 + Delta));
    v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));

    %========================================================
    % Apply Runge–Kutta Cooper–Verner Time-Stepping Scheme
    %========================================================

    tic    % Start timer for this refinement level

    while (time < Tsim)

        % ----------------------------------------------------
        % Adjust Time Step to Avoid Overshoot
        % ----------------------------------------------------

        if (Tsim - time <= dt)
            dt = min(dt, Tsim - time);
        end

        % ----------------------------------------------------
        % 📲 Call RKSlopeEvaluation
        % ----------------------------------------------------
        % INPUT:
        %   time + c(i)*dt     - Intermediate time of stage i
        %   U + Σ a(i,j)k_j    - Stage-specific approximation of
        %                        the solution using previously
        %                        computed stage increments
        %   M1                - System matrix
        %   Beta,Gamma,Delta  - Reaction parameters
        %   Node, cf, bf      - Geometry & boundary parameters
        %
        % OUTPUT:
        %   k_i               - Scaled stage increment (Δt · RHS)
        %
        % Each k_i represents one stage contribution of the
        % Cooper–Verner Runge–Kutta method.

        k1  = dt * RKSlopeEvaluation(time + c(1)*dt,  U, M1, x0, Node, Border,Beta, Gamma, Delta);

        k2  = dt * RKSlopeEvaluation(time + c(2)*dt,  U + a(2,1)*k1, M1, x0, Node, Border,Beta, Gamma, Delta);

        k3  = dt * RKSlopeEvaluation(time + c(3)*dt,  U + a(3,1)*k1 + a(3,2)*k2, M1,...
            x0, Node, Border,Beta, Gamma, Delta);

        k4  = dt * RKSlopeEvaluation(time + c(4)*dt,  U + a(4,1)*k1 + a(4,2)*k2 + a(4,3)*k3, M1,...
            x0, Node, Border,Beta, Gamma, Delta);

        k5  = dt * RKSlopeEvaluation(time + c(5)*dt,  U + a(5,1)*k1 + a(5,2)*k2 + a(5,3)*k3 + a(5,4)*k4, M1,...
            x0, Node, Border,Beta, Gamma, Delta);

        k6  = dt * RKSlopeEvaluation(time + c(6)*dt,  U + a(6,1)*k1 + a(6,2)*k2 + a(6,3)*k3 + a(6,4)*k4 + a(6,5)*k5, M1,...
            x0, Node, Border,Beta, Gamma, Delta);

        k7  = dt * RKSlopeEvaluation(time + c(7)*dt,  U + a(7,1)*k1 + a(7,2)*k2 + a(7,3)*k3 + a(7,4)*k4 + a(7,5)*k5 + a(7,6)*k6, M1,...
            x0, Node, Border,Beta, Gamma, Delta);

        k8  = dt * RKSlopeEvaluation(time + c(8)*dt,  U + a(8,1)*k1 + a(8,2)*k2 + a(8,3)*k3 + a(8,4)*k4 + a(8,5)*k5 + a(8,6)*k6 + a(8,7)*k7, ...
            M1, x0, Node, Border,Beta, Gamma, Delta);

        k9  = dt * RKSlopeEvaluation(time + c(9)*dt,  U + a(9,1)*k1 + a(9,2)*k2 + a(9,3)*k3 + a(9,4)*k4 + a(9,5)*k5 + a(9,6)*k6 + a(9,7)*k7 + a(9,8)*k8, ...
            M1, x0, Node, Border,Beta, Gamma, Delta);

        k10 = dt * RKSlopeEvaluation(time + c(10)*dt, U + a(10,1)*k1 + a(10,2)*k2 + a(10,3)*k3 + a(10,4)*k4 + a(10,5)*k5 + a(10,6)*k6 + a(10,7)*k7 + a(10,8)*k8 + a(10,9)*k9, ...
            M1, x0, Node, Border,Beta, Gamma, Delta);

        k11 = dt * RKSlopeEvaluation(time + c(11)*dt, U + a(11,1)*k1 + a(11,2)*k2 + a(11,3)*k3 + a(11,4)*k4 + a(11,5)*k5 + a(11,6)*k6 + a(11,7)*k7 + a(11,8)*k8 + a(11,9)*k9 + a(11,10)*k10, ...
            M1, x0, Node, Border,Beta, Gamma, Delta);

        % ----------------------------------------------------
        % Apply Runge–Kutta Update Formula
        % ----------------------------------------------------

        U = U + b(1)*k1 + b(2)*k2 + b(3)*k3 + b(4)*k4 + b(5)*k5 + ...
            b(6)*k6 + b(7)*k7 + b(8)*k8 + b(9)*k9 + b(10)*k10 + b(11)*k11;

        time = time + dt;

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

    RunTime(ih)  = toc;
    MaxError(ih) = max(abs(U - BenchMarkSolution));
    RelativeMaxError(ih) = MaxError(ih) / abs(max(BenchMarkSolution - U0));

end

save RK_Cooper_Verner
disp('End Runge_Kutta_Cooper_Verner')

figure(1)
plot(dt_values, MaxError, ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca,'xScale','log','yScale','log')
grid on
