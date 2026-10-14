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
% 🔧 Variable Assignment and Preallocation
%******************************************************************

Tsim = tfin - t0;                 % Total simulation time interval


dt_values        = zeros(Mh,1);          % Time-step sizes
MaxError         = zeros(Mh,1);          % Maximum error at final time
RelativeMaxError = zeros(Mh,1);          % Relative Maximum error at final time
RunTime          = zeros(Mh,1);          % Runtime for each refinement

U  = zeros(N,1);                  % Solution vector

%%% End of Section 1


%% 🚀 Section 2: CLQ Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for ih = 1:Mh

    %========================================================
    % ⏱️ Time-Step Definition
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

    [b, ee, emid, ee1, emid1] = ParametersCalculator(M1, N, dt);

    %========================================================
    % 🔧 Initialization for Time Integration
    %========================================================

    time = 0;
    U    = U0;

    tic

    while (time < Tsim)

        % ----------------------------------------------------
        % Adjust Time Step to Avoid Overshoot
        % ----------------------------------------------------

        if (Tsim - time) <= dt
            dt = min(dt, Tsim - time);
            [b, ee, emid, ee1, emid1] = ParametersCalculator(M1, N, dt);
        end

        % ----------------------------------------------------
        % 📲 Stage 1: Constant Neighbour Predictor
        % ----------------------------------------------------

        [U_Temp, a0] = ConstantNeighbourCalculator(U, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, BC);

        % ----------------------------------------------------
        % 📲 Stage 2: Linear Neighbour Correction
        % ----------------------------------------------------

        [U_Temp, Umid] = LinearNeighbourCalculator('intermediateStage', U_Temp, U, a0, Nx, Nz, ...
            ee, ee1, emid, emid1, b, dt, Neb1, Neb2, Neb3, Neb4);

        Umid = ApplyBoundaryConditions(Umid, Border, Node, time + dt/2, BC);
        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, BC);

        % ----------------------------------------------------
        % 📲 Stage 3: Quadratic Neighbour Correction
        % ----------------------------------------------------

        [U_Temp, Umid] = QuadraticNeighbourCalculator('intermediateStage', Umid, U_Temp, U, a0, Nx, Nz, ...
            ee, ee1, emid, emid1, b, dt, Neb1, Neb2, Neb3, Neb4);

        Umid = ApplyBoundaryConditions(Umid, Border, Node, time + dt/2, BC);
        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, BC);

        % ----------------------------------------------------
        % 📲 Stage 4: Quadratic Neighbour Correction
        % ----------------------------------------------------

        U_Temp = QuadraticNeighbourCalculator('FinalStage', Umid, U_Temp, U, a0, Nx, Nz, ...
            ee, ee1, b, dt, Neb1, Neb2, Neb3, Neb4);

        % ----------------------------------------------------
        %  Update solution with nonlinear reaction contribution,
        %  as formulated in Eq. (3.x) of reference [1]
        % ----------------------------------------------------


        U = 1 ./ ( ...
            1 + exp( Delta * ( Gamma - U_Temp.^Delta ) * Beta * dt ) ...
            .* ( U_Temp.^(-Delta) - 1 ) ...
            ).^(1/Delta);

        time = time + dt;

        % ----------------------------------------------------
        % 🔒 Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        U = ApplyBoundaryConditions(U, Border, Node, time, BC);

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

%%% End of Section 2


%% Section 3: Output and Visualization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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
plot(dt_values(:), MaxError(:), ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
grid on

%%% End of Section 3