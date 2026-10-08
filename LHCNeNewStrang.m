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
%%%                 Leapfrog-Hopscotch Scheme                      %%%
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

    dt_half    = dt / 2;

    [b, ee, ee1] = ParametersCalculator(M1, N, dt);
    [bh, eeh, ee1h] = ParametersCalculator(M1, N, dt_half);

    %========================================================
    % 🔧 Initialization for Time Integration
    %========================================================

    % time        = 0;              % Physical time
    global_step = 0;              % LeapFrog-Hopscotch step counter
    U           = U0;             % Initial condition

    %========================================================
    % ▶️ Time Integration Using LH CNe-CNe Strang Scheme
    %========================================================

    first_set  = even_nodes;
    second_set = odd_nodes;

    tic

        %============================================================
        % Initial Stage 1: Half step for first set of checktable
        %                  with non-lin. treatment for all nodes
        %============================================================

        % First strang step:
        %U = StrangOperatorStep(U, Beta, Gamma, Delta, dt/2);
        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 4) .* (1 - Ud)) .^(1/Delta);

        % Diffusion term:
        U = ConstantNeighbourCalculator_forSubSet(first_set, U, Nx, Nz, ...
            eeh, ee1h, bh, Neb1, Neb2, Neb3, Neb4);

        % Second strang step:
        %U = StrangOperatorStep(U, Beta, Gamma, Delta, dt/2);
        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 4) .* (1 - Ud)) .^(1/Delta);
        
        % Boundary update:
        U = ApplyBoundaryConditions(U, Border, Node, ...
            t0 + dt/2, x0, Beta, Gamma, Delta);

        %============================================================
        % Initial Stage 2: Full step for first set of checktable
        %                  (pure diffusion)
        %============================================================

        % Diffusion term:
        U = ConstantNeighbourCalculator_forSubSet(second_set, U, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

        % Boundary update:
        U = ApplyBoundaryConditions(U, Border, Node, ...
            t0 + dt, x0, Beta, Gamma, Delta);

        %~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    for time = t0+dt : dt : tfin-dt                   % TIME EVOLUTION LOOP
                                                      % -------------------
        
        %=========================================================
        % Time-Loop Stage 1: Full step for first set of checktable
        %                    with non-lin. treatment for all nodes
        %=========================================================

        % First strang step:
        %U = StrangOperatorStep(U, Beta, Gamma, Delta, dt);
        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 2) .* (1 - Ud)) .^(1/Delta);

        % Boundary update:
        U = ApplyBoundaryConditions(U, Border, Node, ...
            time, x0, Beta, Gamma, Delta);

        % Diffusion term:
        U = ConstantNeighbourCalculator_forSubSet(first_set, U, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

        % Second strang step:
        %U = StrangOperatorStep(U, Beta, Gamma, Delta, dt);0
        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 2) .* (1 - Ud)) .^(1/Delta);
        
        % Boundary update:
        U = ApplyBoundaryConditions(U, Border, Node, ...
            time + dt/2, x0, Beta, Gamma, Delta);

        %==========================================================
        % Time-Loop Stage 2: Full step for second set of checktable
        %                    (pure diffusion)
        %==========================================================

        % Diffusion term:
        U = ConstantNeighbourCalculator_forSubSet(second_set, U, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

        % Boundary update:
        U = ApplyBoundaryConditions(U, Border, Node, ...
            time + dt, x0, Beta, Gamma, Delta);

                                                      % -------------------
    end                                               % TIME EVOLUTION LOOP
    %~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    %====================================================
    % Final Stage: Full step for second set of checktable
    %              (pure diffusion)
    %====================================================

    % First strang step:
    %U = StrangOperatorStep(U, Beta, Gamma, Delta, dt/2);
    Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 4) .* (1 - Ud)) .^(1/Delta);

    % Boundary update:
    U = ApplyBoundaryConditions(U, Border, Node, ...
            tfin, x0, Beta, Gamma, Delta);

    % Diffusion term:
    U = ConstantNeighbourCalculator_forSubSet(first_set, U, Nx, Nz, ...
        eeh, ee1h, bh, Neb1, Neb2, Neb3, Neb4);

    % Second strang step:
    %U = StrangOperatorStep(U, Beta, Gamma, Delta, dt/2);
    Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 4) .* (1 - Ud)) .^(1/Delta);

    % Boundary update:
    U = ApplyBoundaryConditions(U, Border, Node, ...
            tfin, x0, Beta, Gamma, Delta);

    RunTime(ih)          = toc;
    MaxError(ih)         = max(abs(U - BenchMarkSolution));
    RelativeMaxError(ih) = MaxError(ih) / max(abs(BenchMarkSolution - U0));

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