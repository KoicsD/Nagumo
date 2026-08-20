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
%%%                 Shifted-Hopscotch Scheme?                      %%%
%%%              (!!!Filename possibly lying!!!)                   %%%
%%%                    CNe / CNe Version                           %%%
%%%                  with Strang Splitting                         %%%
%******************************************************************
% DESCRIPTION:
%
% This script implements the LeapFrog-Hopscotch CNe-CNe method with
% Strang splitting.
%
% The time integration is performed as:
%
%   1) Nonlinear/operator half-step
%   2) Linear diffusion full-step using LeapFrog-Hopscotch CNe-CNe
%   3) Nonlinear/operator half-step
%
%%% End of Section 0

%% ⚙️ Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 📦 Import Data
%******************************************************************

if numel(dbstack) <= 1
    clc;
end
close all;

%--------------------------------------------------------
% Automatic script name detection
%--------------------------------------------------------

scriptName = mfilename;

%--------------------------------------------------------
% Use the same output folder created previously
%--------------------------------------------------------

outputFolder = fullfile(pwd, 'SavedResults');

if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

%--------------------------------------------------------
% Load required input data from SavedResults folder
%--------------------------------------------------------

load(fullfile(outputFolder, 'DataForNumericalMethods.mat'))
load(fullfile(outputFolder, 'myFile.mat'))

disp(['Start ' scriptName])

%******************************************************************
% Variable Assignment and Preallocation
%******************************************************************

%========================================================
% Simulation Time Setup
%========================================================

Tsim = tfin - t0;                 % Total simulation time interval

%========================================================
% 📊 Memory Allocation
%========================================================

dt_values         = zeros(Mh,1);  % Time-step sizes
MaxError          = zeros(Mh,1);  % Maximum error at final time
RelativeMaxError  = zeros(Mh,1);  % Relative Maximum error at final time
RunTime           = zeros(Mh,1);  % Runtime for each refinement

U        = zeros(N,1);            % Solution vector
U_Temp   = zeros(N,1);            % Temporary solution vector
U_half   = zeros(N,1);            % Quarter-step solution
U_full   = zeros(N,1);            % Half-step solution

%%% End of Section 1
%% Section 2: LeapFrog-Hopscotch CNe-CNe Scheme with Strang Splitting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 🧩 Checkerboard Splitting
%******************************************************************

even_nodes = [];
odd_nodes  = [];

for k = 1:N

    ix = mod(k-1, Nx) + 1;
    iz = floor((k-1)/Nx) + 1;

    if mod(ix + iz, 2) == 0
        even_nodes = [even_nodes; k];
    else
        odd_nodes = [odd_nodes; k];
    end

end

%******************************************************************
% 🔄 Loop over time-step refinements
%******************************************************************

for ih = 1:1:Mh

    %========================================================
    % ⏱️ Time-step Definition
    %========================================================

    dt_original = Tsim / (2^(ih - 1));  % Original time-step size
    dt          = dt_original;          % Current time-step size
    dt_values(ih,1) = dt_original;

    fprintf('⏳ %s Scheme: Time step iteration %d out of %d\n', scriptName, ih, Mh);

    %========================================================
    % 📲 Call NeighbourCalculator
    %========================================================

    [Neb1, Neb2, Neb3, Neb4] = NeighbourCalculator(M1, Nx, Nz);

    %========================================================
    % 📲 Call ParametersCalculator
    %========================================================

    dt_quarter = dt / 4;
    dt_half    = dt / 2;

    [bq, eeq, ee1q] = ParametersCalculator(M1, N, dt_quarter);
    [bh, eeh, ee1h] = ParametersCalculator(M1, N, dt_half);

    %========================================================
    % 🔧 Initialization for Time Integration
    %========================================================

    time        = 0;              % Physical time
    global_step = 0;              % LeapFrog-Hopscotch step counter
    U           = U0;             % Initial condition

    %========================================================
    % ▶️ Time Integration Using LH CNe-CNe Strang Scheme
    %========================================================

    tic

    while (time < Tsim)

        % ----------------------------------------------------
        % Adjust time-step to avoid exceeding final time
        % ----------------------------------------------------

        if (Tsim - time) <= dt

            dt = min(dt, Tsim - time);

            dt_quarter = dt / 4;
            dt_half    = dt / 2;

            [bq, eeq, ee1q] = ParametersCalculator(M1, N, dt_quarter);
            [bh, eeh, ee1h] = ParametersCalculator(M1, N, dt_half);

        end

        global_step = global_step + 1;

        % ----------------------------------------------------
        % Alternating LeapFrog-Hopscotch order
        % ----------------------------------------------------

        if mod(global_step,2) == 1
            first_set  = even_nodes;
            second_set = odd_nodes;
        else
            first_set  = odd_nodes;
            second_set = even_nodes;
        end

        % ----------------------------------------------------
        % 1) Nonlinear term: First Strang operator half-step
        % ----------------------------------------------------

        U_Temp = StrangOperatorStep(U, Beta, Gamma, Delta, dt);

        % ----------------------------------------------------
        % 2) Diffusion term: full-step using LeapFrog-Hopscotch CNe-CNe
        % ----------------------------------------------------
        % Stage 1: Quarter-step CNe update for first set
        % ----------------------------------------------------

        U_half = ConstantNeighbourCalculator(U_Temp, Nx, Nz, ...
            eeq, ee1q, bq, Neb1, Neb2, Neb3, Neb4);

        U_Temp(first_set) = U_half(first_set);

        % ----------------------------------------------------
        % Stage 2: Half-step CNe update for second set
        % ----------------------------------------------------

        U_full = ConstantNeighbourCalculator(U_Temp, Nx, Nz, ...
            eeh, ee1h, bh, Neb1, Neb2, Neb3, Neb4);

        U_Temp(second_set) = U_full(second_set);

        % ----------------------------------------------------
        % Stage 3: Half-step CNe update for first set
        % ----------------------------------------------------

        U_full = ConstantNeighbourCalculator(U_Temp, Nx, Nz, ...
            eeh, ee1h, bh, Neb1, Neb2, Neb3, Neb4);

        U_Temp(first_set) = U_full(first_set);

        % ----------------------------------------------------
        % Stage 4: Half-step CNe update for second set
        % ----------------------------------------------------

        U_full = ConstantNeighbourCalculator(U_Temp, Nx, Nz, ...
            eeh, ee1h, bh, Neb1, Neb2, Neb3, Neb4);

        U_Temp(second_set) = U_full(second_set);

        % ----------------------------------------------------
        % Stage 5: Quarter-step CNe closing update for first set
        % ----------------------------------------------------

        U_half = ConstantNeighbourCalculator(U_Temp, Nx, Nz, ...
            eeq, ee1q, bq, Neb1, Neb2, Neb3, Neb4);

        U_Temp(first_set) = U_half(first_set);

        % ----------------------------------------------------
        % Boundary condition update after diffusion step
        % ----------------------------------------------------

        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, ...
            time + dt, x0, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % 3) Nonlinear term: Second Strang operator half-step
        % ----------------------------------------------------

        U = StrangOperatorStep(U_Temp, Beta, Gamma, Delta, dt);

        % ----------------------------------------------------
        % Advance physical time
        % ----------------------------------------------------

        time = time + dt;

        % ----------------------------------------------------
        % Enforce boundary values at new time level
        % ----------------------------------------------------

        U = ApplyBoundaryConditions(U, Border, Node, ...
            time, x0, Beta, Gamma, Delta);

    end

    RunTime(ih)          = toc;
    MaxError(ih)         = max(abs(U - BenchMarkSolution));
    RelativeMaxError(ih) = MaxError(ih) / max(abs(BenchMarkSolution));

end

%%% End of Section 2
%% Section 3: Save Results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

save(fullfile(outputFolder, [scriptName '.mat']))
disp(['End ' scriptName])

%%% End of Section 3
%% Section 4: Convergence Plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure(1)
plot(dt_values, MaxError, ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca,'XScale','log')
set(gca,'YScale','log')
grid on

%%% End of Section 4