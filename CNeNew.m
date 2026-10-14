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
%%%                   Constant Neighbour Scheme                    %%%
%%%                          (CNe)                                 %%%
%******************************************************************
% DESCRIPTION:
%
% The Constant Neighbour (CNe) method is an explicit time-integration
% scheme originally introduced by Endre Kovács and András Gilicz [2]
% for the heat conduction equation.
%
% The method was later further developed and optimized by Kovács and
% his team for nonlinear diffusion and diffusion–reaction
% systems, including Nagumo-type equations [1].
%
% The method is:
%   - Unconditionally stable
%   - Positivity preserving
%
% The method is particularly suitable for stiff problems where
% conventional explicit schemes become unstable.
%
% Note:
% Variable names and notation may differ slightly from the reference,
% but all are clearly defined and documented within this code.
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

dt_values        = zeros(Mh,1);          % Time-step sizes
MaxError         = zeros(Mh,1);          % Maximum error at final time
RelativeMaxError = zeros(Mh,1);          % Relative Maximum error at final time
RunTime          = zeros(Mh,1);          % Runtime for each refinement

U  = zeros(N,1);                  % Solution vector

%%% End of Section 1
%% Section 2: Constant Neighbour (CNe) Scheme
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
    %                time-stepping method (CNe, LNe, CLQ).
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
    % ▶️ Time Integration Using CNe Scheme
    %========================================================

    tic   % Start timer

    while (time < Tsim)

        % ----------------------------------------------------
        % Adjust time-step to avoid exceeding final time
        % ----------------------------------------------------

        if (Tsim - time) <= dt
            dt = min(dt, Tsim - time);
            [b, ee, ee1] = ParametersCalculator(M1, N, dt);
        end

        % ----------------------------------------------------
        % 📲 Call ConstantNeighbourCalculator
        % ----------------------------------------------------
        %
        % Inputs:
        %   All physical, spatial, and scheme-related parameters are passed
        %   below (predefined in SystemSetUp.m).
        %
        % Outputs:
        %   U_Temp : Solution computed by the CNe scheme (before applying reaction term)
        %
        % Note:
        %   Details of the computation are described inside the
        %   ConstantNeighbourCalculator function.

        U_Temp = ConstantNeighbourCalculator(U, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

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