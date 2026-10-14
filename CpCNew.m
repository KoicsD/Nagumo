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
%%%                          (CpC)                                 %%%
%******************************************************************
% DESCRIPTION:
%
% The Constant Predictor-Corrector (CpC) method is derived from the
% Constant Neighbour (CNe) method.
%
% The method has two CNe-type stages:
%   - Half-step prediction
%   - Full-step correction using the predicted neighbour values
%
% For full reference details, see Section 999 (References) in SystemSetUp.m script.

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
%  Variable Assignment and Preallocation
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

U       = zeros(N,1);             % Solution vector
U_Temp  = zeros(N,1);             % Half-step predicted solution
U_Diff  = zeros(N,1);             % Diffusion-updated solution

%%% End of Section 1
%% Section 2: Constant Predictor-Corrector (CpC) Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 🔄 Loop over time-step refinements
%******************************************************************

for ih = 1:1:Mh

    %========================================================
    % ⏱️ Time-step Definition
    %========================================================

    dt = Tsim / (2^(ih - 1));     % Current time-step size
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

    time = 0;                     % Physical time
    U    = U0;                    % Initial condition

    %========================================================
    % ▶️ Time Integration Using CpC Scheme
    %========================================================

    tic   % Start timer

    while (time < Tsim)

        % ----------------------------------------------------
        % Adjust time-step to avoid exceeding final time
        % ----------------------------------------------------

        if (Tsim - time) <= dt
            dt = min(dt, Tsim - time);

            [b,  ee,  ee1 ] = ParametersCalculator(M1, N, dt);
            [bh, eeh, ee1h] = ParametersCalculator(M1, N, dt/2);
        end

        % ----------------------------------------------------
        % 📲 Stage 1: Half-step CNe prediction
        % ----------------------------------------------------

        U_Temp = ConstantNeighbourCalculator(U, Nx, Nz, ...
            eeh, ee1h, bh, Neb1, Neb2, Neb3, Neb4);

        % ----------------------------------------------------
        % 🔒 Boundary Condition Update at Half Time Step
        % ----------------------------------------------------

        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, ...
            time + dt/2, BC);

        % ----------------------------------------------------
        % 📲 Stage 2: Full-step CpC correction
        % ----------------------------------------------------
        U = ConstantNeighbourCalculator(U, U_Temp, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

        % ----------------------------------------------------
        %  Update solution with nonlinear reaction contribution,
        %  as formulated in Eq. (3.x) of reference [1]
        % ----------------------------------------------------

        U = 1 ./ ( ...
            1 + exp( Delta * ( Gamma - U.^Delta ) * Beta * dt ) ...
            .* ( U.^(-Delta) - 1 ) ...
            ).^(1/Delta);

        time = time + dt;

        % ----------------------------------------------------
        % 🔒 Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        U = ApplyBoundaryConditions(U, Border, Node, ...
            time, BC);

    end

    RunTime(ih)          = toc;
    Error_array          = U - BenchMarkSolution;
    Change_array         = BenchMarkSolution - U0;
    RelErr_array         = Error_array ./ Change_array;
    MaxError(ih)         = max(abs(Error_array));
    RelativeMaxError(ih) = MaxError(ih) / max(abs(Change_array));
    figure(1); PlotMathFunction(U, Node, Nx, Nz); title('Algorithmic Output')
    figure(2); PlotMathFunction(Error_array, Node, Nx, Nz); title('Absolute Error')
    figure(3); PlotMathFunction(RelErr_array, Node, Nx, Nz); title('Local Relative Error')

end

%******************************************************************
% 💾 Save Results
%******************************************************************

save(fullfile(outputFolder, [scriptName '.mat']), ...
    "Lx", "Lz", "Nx", "Nz", "t0", "tfin", "Mh", ...
    "dt_values", "RunTime", "MaxError", "RelativeMaxError")
disp(['End ' scriptName])

%******************************************************************
% 📈 Convergence Plot
%******************************************************************

close all
figure(1)
plot(dt_values, MaxError, ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca,'XScale','log')
set(gca,'YScale','log')
grid on