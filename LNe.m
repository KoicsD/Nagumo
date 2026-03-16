%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                           %%%
% Date    : 02.02.2026                                             %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com             %%%
%-----------------------------------------------------------------
% Affiliation:                                                     %%%
%   Endre Kovács — University of Miskolc,                          %%%
%                  Institute of Physics and Electrical Engineering %%%
%                                                                  %%%
%   Mahmoud Saleh — Technical University of Munich (TUM),          %%%
%                     TUM School of Life Sciences,                 %%%
%                     BioPAT and Digitalization Group              %%%
%******************************************************************
%%%                   Linear Neighbour Scheme                      %%%
%%%                          (LNe)                                 %%%
%******************************************************************
% DESCRIPTION:
%
% The Linear Neighbour (LNe) method is an explicit time‑integration
% scheme developed as an extension of the Constant Neighbour (CNe)
% approach originally introduced by Endre Kovács in 2020 for the 
% heat conduction equation.
%
% The method was later further developed and optimized by Kovács and
% his team for nonlinear diffusion and diffusion–reaction
% systems, including Nagumo-type equations [1].

% In the LNe method, the assumption of constant neighbouring states
% within a time step is relaxed by allowing a linear variation of
% the neighbouring values. This leads to a higher‑order predictor–
% corrector‑type formulation compared to CNe.
%
% The method:
%   - unconditionally stable for diffusion‑type problems
%   - Preserves positivity
%   - Achieves higher temporal accuracy than the basic CNe scheme
%
% The theoretical background and derivation of the LNe method are
% provided in [3]
%
%%% End of Section 0
%% ⚙️ Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 📦 Import Data
%******************************************************************

clear;
clc;
close all;

disp('Start LNe')
load DataForNumericalMethods
load myFile

%******************************************************************
%  Variable Assignment and Preallocation
%******************************************************************

%========================================================
% Simulation Time Setup
%========================================================

Tsim = tfin - t0;   % Total simulation time interval       

%========================================================
% 📊 Memory Allocation
%========================================================

dt_values = zeros(Mh,1);          % Time-step sizes
MaxError  = zeros(Mh,1);          % Maximum error at final time
RunTime   = zeros(Mh,1);          % Runtime for each refinement

U  = zeros(N,1);                  % Solution vector


%%% End of Section 1
%% Section 2: Linear Neighbour (LNe) Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 🔄 Loop over time-step refinements
%******************************************************************

for ih = 1:Mh

    %========================================================
    % ⏱️ Time-step Definition
    %========================================================

    dt = Tsim / (2^(ih - 1));  % Time step size
    dt_values(ih,1) = dt;

    fprintf('⏳ LNe Scheme: Time step iteration %d out of %d\n', ih, Mh);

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
    % particle-based methods such as SPH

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
    %   b, ee, ee1 : Coefficients used throughout the multi-stage 
%                           time-stepping method (CNe, LNe, CLQ)
    %
    %     - These control how the solution is updated at each time step.
    %     - Their exact formulas are defined inside the ParametersCalculator function.

    [b, ee, ee1] = ParametersCalculator(M1, N, dt);

    %========================================================
    % 🔧 Initialization for Time Integration
    %========================================================

    time = 0;                     % Physical time
    U    = U0;                    % Initial condition

    %========================================================
    % ▶️ Time Integration Using LNe Scheme
    %========================================================

    tic  % Start timer

    while (time < Tsim)

        % ----------------------------------------------------
        % Adjust time-step to avoid exceeding final time
        % ----------------------------------------------------
        if (Tsim - time) <= dt
            dt = min(dt, Tsim - time);
            [b, ee, ee1] = ParametersCalculator(M1, N, dt);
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

        [U_Temp, a0] = ConstantNeighbourCalculator( ...
            Border, Node, x0, Nx, Nz, ...
            Neb1, Neb2, Neb3, Neb4, ...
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
        %   U_Temp : Solution computed by the LNe scheme (before applying reaction term)
        %
        % Note:
        %   Details of the computation are described inside the
        %   ConstantNeighbourCalculator function.

        U_Temp = LinearNeighbourCalculator( ...
            Border, Node, x0, Nx, Nz, ...
            Neb1, Neb2, Neb3, Neb4, ...
            U_Temp, U, a0, ee, ee1, b, time, dt, Beta, Gamma, Delta);

        % ----------------------------------------------------
        %  Apply nonlinear reaction term (see Eq. (3.4) in [1])
        % ----------------------------------------------------

        U = U_Temp .* (1 + Beta * dt * (1 + Gamma) .* U_Temp .^ Delta) ...
            ./ (1 + Beta * dt * (U_Temp .^ (2 * Delta) + Gamma));

        time = time + dt;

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

%%% End of Section 2
%% Section 3: Output and Visualization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 💾 Save Results
%******************************************************************

save LNe
disp('End LNe')

%******************************************************************
% 📈 Convergence Plot
%******************************************************************

figure(1)
plot(dt_values, MaxError, ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca,'XScale','log')
set(gca,'YScale','log')
grid on

%%% End of Section 3
