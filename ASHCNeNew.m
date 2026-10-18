%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                           %%%
% Date    : 19.08.2026                                             %%%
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
%%%              Asymetric-Hopscotch Scheme                        %%%
%%%                    CNe / CNe Version                           %%%
%******************************************************************
% DESCRIPTION:
%
% This script implements the Asymmetric-Hopscotch method using the
% Constant Neighbour (CNe) scheme.
%
% The computational nodes are divided into two checkerboard groups:
%
%   - Even nodes
%   - Odd nodes
%
% The diffusion update is performed through quarter-step and half-step
% CNe stages in a LeapFrog-Hopscotch sequence.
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
%% Section 2: LeapFrog-Hopscotch CNe-CNe Scheme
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

for ih = 4:1:Mh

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

   [bh, eeh, ee1h] = ParametersCalculator(M1, N, dt_half);
   [b, ee, ee1] = ParametersCalculator(M1, N, dt);
    %========================================================
    % 🔧 Initialization for Time Integration
    %========================================================

    U           = U0;             % Initial condition

    %========================================================
    % ▶️ Time Integration Using LeapFrog-Hopscotch Scheme
    %========================================================

    tic

    for time = t0 : dt : tfin-dt
   
        %====================================================
        % Diffusion Stage 1: Half step for odd nodes
        %             with boundary condition update
        %====================================================

        U = ConstantNeighbourCalculator_forSubSet(odd_nodes, U, Nx, Nz, ...
            eeh, ee1h, bh, Neb1, Neb2, Neb3, Neb4);

        U = ApplyBoundaryConditions(U, Border, Node, time+dt/2, BC);

        %====================================================
        % Diffusion Stage 2: Full step for even nodes
        %             with boundary condition update
        %====================================================

        U = ConstantNeighbourCalculator_forSubSet(even_nodes, U, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

        U = ApplyBoundaryConditions(U, Border, Node, time+dt, BC);

        %====================================================
        % Diffusion Stage 3: Half step for odd nodes
        %====================================================

        U = ConstantNeighbourCalculator_forSubSet(odd_nodes, U, Nx, Nz, ...
            eeh, ee1h, bh, Neb1, Neb2, Neb3, Neb4);

        %====================================================
        % Treating non-linear term with bound. cond. update
        %====================================================

        U = 1 ./ ( ...
            1 + exp( Delta * ( Gamma - U.^Delta ) * Beta * dt ) ...
            .* ( U.^(-Delta) - 1 ) ...
            ).^(1/Delta);

        U = ApplyBoundaryConditions(U, Border, Node, time + dt, BC);

    end % for time = t0 : dt : tfin-dt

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

%%% End of Section 2
%% Section 3: Save Results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

save(fullfile(outputFolder, [scriptName '.mat']), ...
    "Lx", "Lz", "Nx", "Nz", "t0", "tfin", "Mh", ...
    "dt_values", "RunTime", "MaxError", "RelativeMaxError")
disp(['End ' scriptName])

%%% End of Section 3
%% Section 4: Convergence Plot
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

close all
figure(1)
plot(dt_values, MaxError, ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca,'XScale','log')
set(gca,'YScale','log')
grid on

%%% End of Section 4