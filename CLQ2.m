%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                           %%%
% Date    : 02.02.2026                                             %%%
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
%%%                   Quadratic Neighbour Scheme                   %%%
%%%                          (CLQ2)                                 %%%
%******************************************************************
% DESCRIPTION:
%
% The Constant-Linear-Quadratic (CLQ2) method is an explicit, multi-stage
% time-integration scheme designed to solve diffusion and reaction–diffusion
% systems with improved temporal accuracy.
%
% This scheme builds upon and extends the Constant Neighbour (CNe) and 
% Linear Neighbour (LNe) methods introduced by Kovács et al. (2024) [1].
%
% ▶️ Time integration is performed in four successive stages:
%
%   1️⃣ **CNe Stage**  : Predicts U(t + Δt) using constant neighbor assumption.
%   2️⃣ **LNe Stage**  : Improves the solution using linear neighbor variation,
%                        providing intermediate (t + Δt/2) and final (t + Δt) states.
%   3️⃣ **CLQ Stage**  : Applies quadratic correction using Umid and U_Pred
%                        to refine both mid- and end-time predictions.
%   4️⃣ **CLQ2 Stage** : Final correction step applied to U(t + Δt), leveraging
%                        the latest Umid and U_Pred for maximum accuracy.
%
% 🔁 This four-stage update is repeated over multiple time steps until
%     the simulation reaches the final time `tfin`.

%%% End of Section 0

%% ⚙️ Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 📦 Import Data
%******************************************************************

clear;
clc;
close all;

disp('Start CLQ2')

load DataForNumericalMethods
load myFile

%******************************************************************
% 🔧 Variable Assignment and Preallocation
%******************************************************************

%========================================================
% Simulation Time Setup
%========================================================

Tsim = tfin - t0;                 % Total simulation time interval
Mh =16;
%========================================================
% 📊 Memory Allocation
%========================================================

dt_values = zeros(Mh,1);          % Time step sizes
MaxError  = zeros(Mh,1);          % Max error at each refinement
RunTime   = zeros(Mh,1);          % Runtime tracking

U  = zeros(N,1);                  % Solution vector

%%% End of Section 1

%% 🚀 Section 2: CLQ Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 🔁 Loop Over Time-Step Refinements
%******************************************************************

for ih = 1:1:Mh

    %========================================================
    % ⏱️ Time-Step Definition
    %========================================================

    dt = (Tsim) / (2^(ih - 1));     % Time step for current refinement
    dt_values(ih, 1) = dt;

    fprintf('⏳ CLQ Scheme: Time step iteration %d out of %d\n', ih, Mh);

    %========================================================
    % 📲 Call NeighbourCalculator
    %========================================================
    %
    % Inputs:
    %   All physical, spatial, and scheme-related parameters are passed
    %   below (predefined in SystemSetUp.m).
    %
    % Outputs:
    %   Neb1 : Vector of Left neighbor indices for each node
    %   Neb2 : Vector of Right neighbor indices for each node
    %   Neb3 : Vector of neighbor indices for each node
    %   Neb4 : Vector of neighbor indices for each node
    %
    % These Vectors provide fast access to neighboring nodes
    % during the spatial update step
    % The neighbor relations are extracted from the system matrix M1.
    % While the numerical scheme can be implemented without explicitly
    % storing neighbor vectors, their use significantly simplifies and
    % accelerates the computations.
    %
    % Conceptually, this approach is similar to neighbor lists used in
    % particle-based methods such as SPH.

    [Neb1, Neb2, Neb3, Neb4] = NeighbourCalculator(M1, Nx, Nz);

    %========================================================
    % 📲 Call ParametersCalculator
    %========================================================
    %
    % Inputs:
    %   All physical, spatial, and scheme-related parameters are passed
    %   below (predefined in SystemSetUp.m).
    %
    % Outputs:
    %   b, ee, ee1, emid, emid1 : Coefficients used throughout the multi-stage
    %                                 time-stepping methods (CNe, LNe, CLQ)
    %
    %     - These control how the solution is updated at each time step.
    %     - Their exact formulas are defined inside the ParametersCalculator function.

    [b, ee, emid, ee1, emid1] = ParametersCalculator(M1, N, dt);

    %========================================================
    % 🔧 Initialization for Time Integration
    %========================================================

    time = 0;
    U    = U0;

    %========================================================
    % ▶️ Time Integration Using CLQ Scheme
    %========================================================

    tic  % Start timer for this simulation

    while (time < Tsim)

        % ----------------------------------------------------
        % Adjust Time Step to Avoid Overshoot
        % ----------------------------------------------------

        if ((Tsim - time) <= dt)
            dt = min(dt, Tsim - time);
            [b, ee, emid, ee1, emid1] = ParametersCalculator(M1, N, dt);
        end

        % ----------------------------------------------------
        % 📲 Call ConstantNeighbourCalculator ( stage 1)
        % ----------------------------------------------------
        %
        % Inputs:
        %   All physical, spatial, and scheme-related parameters are passed
        %   below (predefined in SystemSetUp.m).
        %
        % Outputs:
        %   U_Temp : Solution computed by the CNe scheme (before applying reaction term)
        %   a0     : Coefficient used in the CNe time-stepping method
        %
        % Note:
        %   Details of the computation are described inside the
        %   ConstantNeighbourCalculator function.

        [U_Temp, a0] = ...
            ConstantNeighbourCalculator(Border, Node, x0, Nx, Nz, Neb1, Neb2, Neb3, Neb4,...
            U, ee, ee1, b, time, dt, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % 📲 Call LinearNeighbourCalculator (Stage 2)
        % ----------------------------------------------------
        %
        % Inputs:
        %   All physical, spatial, and scheme-related parameters are passed
        %   below (predefined in SystemSetUp.m).
        %
        % Outputs:
        %   U_Temp : Solution computed by the LNe scheme at time + dt (before applying reaction term)
        %
        %   Umid   : Solution computed by the LNe scheme at time + dt/2 (before applying reaction term)
        %
        % Note:
        %   Details of the computation are described inside the
        %   ConstantNeighbourCalculator function.

        [U_Temp, Umid] = ...
            LinearNeighbourCalculator(Border, Node, x0, Nx, Nz, Neb1, Neb2, Neb3, Neb4,...
            U_Temp, U, a0, ee, ee1, emid, emid1, b, time, dt, Beta, Gamma, Delta);

        % ----------------------------------------------------
        %  📲 QuadraticNeighbourCalculator (Stage 3)
        % ----------------------------------------------------
        %
        % Inputs:
        %   All physical, spatial, and scheme-related parameters are passed
        %   below (predefined in SystemSetUp.m).
        %
        % Outputs:
        %   U_Temp : Solution computed by the CLQ scheme at time + dt (before applying reaction term)
        %
        %   Umid   : Solution computed by the CLQ scheme at time + dt/2 (before applying reaction term)
        %
        % Note:
        %   Details of the computation are described inside the
        %   ConstantNeighbourCalculator function.

        [U_Temp, Umid] = ...
            QuadraticNeighbourCalculator(Border, Node, x0, Nx, Nz, Neb1, Neb2, Neb3, Neb4,...
            Umid, U_Temp, U, a0, ee, ee1, emid, emid1, b, time, dt, Beta, Gamma, Delta);

        % ----------------------------------------------------
        %  📲 QuadraticNeighbourCalculator (Stage 4)
        % ----------------------------------------------------
        %
        % Inputs:
        %   All physical, spatial, and scheme-related parameters are passed
        %   below (predefined in SystemSetUp.m).
        %
        % Outputs:
        %   U_Temp : Solution computed by the CLQ2 scheme at time + dt (before applying reaction term)
        %
        % Note:
        %   Details of the computation are described inside the
        %   ConstantNeighbourCalculator function.

        [U_Temp] = ...
            QuadraticNeighbourCalculator(Border, Node, x0, Nx, Nz, Neb1, Neb2, Neb3, Neb4,...
            Umid, U_Temp, U, a0, ee, ee1, emid, emid1, b, time, dt, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % Apply nonlinear reaction term (see Eq. (3.4) in [1])
        % ----------------------------------------------------


        U = U_Temp .* (1 + Beta * dt * (1 + Gamma) .* U_Temp .^ Delta) ...
            ./ (1 + Beta * dt * (U_Temp .^ (2 * Delta) + Gamma));

        time = time + dt; % Advance simulation time
                % ----------------------------------------------------
        % 🔒 Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        Kappa = sqrt(4 * Beta * (1 + Delta));
        Sigma = (Kappa * Delta) / (4 * (1 + Delta));
        v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);

            U(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                (x_i - v * (time) - x0))))^(1 / Delta);

        end

    end

    RunTime(ih) = toc;
    MaxError(ih) = max(abs(U - BenchMarkSolution));

end

%******************************************************************
% 💾 Save Results
%******************************************************************

save CLQ2
disp('End CLQ2')

%******************************************************************
% 📈 Convergence Plot
%******************************************************************

figure(1)
plot(dt_values(:), MaxError(:), ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca, 'xScale', 'log')
set(gca, 'yScale', 'log')
grid on
