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
%%%              Constant Predictor-Corrector Scheme               %%%
%%%                    with Strang Splitting                       %%%
%%%                          (CpC)                                 %%%
%******************************************************************
% DESCRIPTION:
%
% This script is built from the Constant Predictor-Corrector (CpC)
% method and modified to use Strang splitting.
%
% The time integration is performed as:
%
%   1) Nonlinear/operator half-step
%   2) Linear diffusion full-step using two-stage CpC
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
Mh   = Mh - 1;                    % Number of time-step refinements

%========================================================
% 📊 Memory Allocation
%========================================================

dt_values         = zeros(Mh,1);  % Time-step sizes
MaxError          = zeros(Mh,1);  % Maximum error at final time
RelativeMaxError  = zeros(Mh,1);  % Relative Maximum error at final time
RunTime           = zeros(Mh,1);  % Runtime for each refinement

U       = zeros(N,1);             % Solution vector
U_Temp  = zeros(N,1);             % Temporary solution vector
U_Half  = zeros(N,1);             % Half-step predicted solution

%%% End of Section 1
%% Section 2: CpC Scheme with Strang Splitting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for ih = 1:Mh

    %========================================================
    % ⏱️ Time-step Definition
    %========================================================

    dt = Tsim / (2^(ih - 1));
    dt_values(ih,1) = dt;

    fprintf('⏳ %s Scheme: Time step iteration %d out of %d\n', scriptName, ih, Mh);

    %========================================================
    % 📲 Call NeighbourCalculator
    %========================================================

    [Neb1, Neb2, Neb3, Neb4] = NeighbourCalculator(M1, Nx, Nz);

    %========================================================
    % 📲 Call ParametersCalculator
    %========================================================

    [b,  ee,  ee1 ] = ParametersCalculator(M1, N, dt);
    [bh, eeh, ee1h] = ParametersCalculator(M1, N, dt/2);

    %========================================================
    % 🔧 Initialization for Time Integration
    %========================================================

    time = 0;
    U    = U0;

    tic

    while (time < Tsim)

        % ----------------------------------------------------
        % Adjust time-step to avoid exceeding final time
        % ----------------------------------------------------

        if (Tsim - time) <= dt
            dt = Tsim - time;

            [b,  ee,  ee1 ] = ParametersCalculator(M1, N, dt);
            [bh, eeh, ee1h] = ParametersCalculator(M1, N, dt/2);
        end

        % ----------------------------------------------------
        % 1) Nonlinear term: First Strang operator half-step
        % ----------------------------------------------------

        Ud = U .^Delta;
        U_Temp = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 2) .* (1 - Ud)) .^(1/Delta);

        % ----------------------------------------------------
        % 2) Diffusion term: full-step using CpC
        % ----------------------------------------------------
        % Stage 1: Constant Neighbour Half-Step Predictor
        % ----------------------------------------------------

        U_Half = ConstantNeighbourCalculator(U_Temp, Nx, Nz, ...
            eeh, ee1h, bh, Neb1, Neb2, Neb3, Neb4);

        U_Half = ApplyBoundaryConditions(U_Half, Border, Node, ...
            time + dt/2, x0, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % Stage 2: Constant Neighbour Full-Step Corrector
        % ----------------------------------------------------

        U_Temp = ConstantNeighbourCalculator(U_Temp, U_Half, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, ...
            time + dt, x0, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % 3) Nonlinear term: Second Strang operator half-step
        % ----------------------------------------------------

        Ud = U_Temp .^Delta;
        U = U_Temp ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 2) .* (1 - Ud)) .^(1/Delta);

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