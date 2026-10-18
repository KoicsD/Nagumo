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
%%%        Unconditionally Positive Finite Difference Scheme        %%%
%%%                         (UPFD)                                 %%%
%******************************************************************
% DESCRIPTION:
%
% The UPFD method is an explicit-type positivity-preserving scheme.
%
% It treats the actual node implicitly and the neighboring nodes
% explicitly. In one-dimensional diffusion, the classical UPFD update is
%
%   u_i^{n+1} =
%   ( u_i^n + r * (u_{i-1}^n + u_{i+1}^n) ) / (1 + 2*r)
%
% where
%
%   r = alpha * dt / dx^2.
%
% In this implementation, the neighboring-node information is provided by
% the NeighbourCalculator function, and the time-step-dependent coefficient
% b is provided by the ParametersCalculator function.
%
% The nonlinear reaction contribution is applied after the UPFD diffusion
% step using the same reaction update formula as in the CNe scheme.
%
% For full reference details, see Section 999 (References) in
% SystemSetUp.m script.

%%% End of Section 0


%% Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% Import Data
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
% Memory Allocation
%========================================================

dt_values          = zeros(Mh,1); % Time-step sizes
MaxError           = zeros(Mh,1); % Maximum error at final time
RelativeMaxError   = zeros(Mh,1); % Relative maximum error at final time
RunTime            = zeros(Mh,1); % Runtime for each refinement

U = zeros(N,1);                   % Solution vector

%%% End of Section 1


%% Section 2: UPFD Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% Loop over time-step refinements
%******************************************************************

for ih = 4:Mh

    %========================================================
    % Time-step Definition
    %========================================================

    dt = Tsim / (2^(ih - 1));      % Current time-step size
    dt_values(ih,1) = dt;

    fprintf('⏳ %s Scheme: Time step iteration %d out of %d\n', ...
        scriptName, ih, Mh);

    %========================================================
    % Call NeighbourCalculator
    %========================================================
    %
    % Inputs:
    %   M1 : System matrix
    %   Nx : Number of grid nodes in x-direction
    %   Nz : Number of grid nodes in z-direction
    %
    % Outputs:
    %   Neb1 : Neighbor index vector
    %   Neb2 : Neighbor index vector
    %   Neb3 : Neighbor index vector
    %   Neb4 : Neighbor index vector
    %
    % These vectors provide fast access to neighboring nodes during
    % the UPFD spatial update step.

    [Neb1, Neb2, Neb3, Neb4] = NeighbourCalculator(M1, Nx, Nz);

    %========================================================
    % Call ParametersCalculator
    %========================================================
    %
    % Inputs:
    %   M1 : System matrix
    %   N  : Number of nodes
    %   dt : Current time-step size
    %
    % Outputs:
    %   b, ee, ee1 : Coefficients used by the numerical methods.
    %
    % For the UPFD scheme, only b is required. The outputs ee and ee1
    % are kept for compatibility with the existing ParametersCalculator
    % function structure.

    [b, ee, ee1] = ParametersCalculator(M1, N, dt);

    %========================================================
    % Initialization for Time Integration
    %========================================================

    time = 0;                      % Physical time
    U    = U0;                     % Initial condition

    %========================================================
    % Time Integration Using UPFD Scheme
    %========================================================

    tic   % Start timer

    while time < Tsim

        % ----------------------------------------------------
        % Adjust time-step to avoid exceeding final time
        % ----------------------------------------------------

        if (Tsim - time) <= dt
            dt_current = Tsim - time;
            [b, ee, ee1] = ParametersCalculator(M1, N, dt_current); 
        else
            dt_current = dt;
        end

        % ----------------------------------------------------
        % Call UPFDCalculator
        % ----------------------------------------------------
        %
        % Inputs:
        %   U             : Current solution vector
        %   Nx, Nz        : Grid dimensions
        %   b             : UPFD coefficient from ParametersCalculator
        %   Neb1,...,Neb4 : Neighbor index vectors
        %
        % Output:
        %   U_Temp        : Solution after UPFD diffusion update

        U_Temp = UPFDScheme(U, Nx, Nz, dt, b, Neb1, Neb2, Neb3, Neb4);

        % ----------------------------------------------------
        %  Update solution with nonlinear reaction contribution,
        %  as formulated in Eq. (3.x) of reference [1]
        % ----------------------------------------------------

        U = 1 ./ ( ...
            1 + exp( Delta * ( Gamma - U_Temp.^Delta ) * Beta * dt ) ...
            .* ( U_Temp.^(-Delta) - 1 ) ...
            ).^(1/Delta);


        time = time + dt_current;

        % ----------------------------------------------------
        % Dirichlet Boundary Condition Update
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
% Save Results
%******************************************************************

save(fullfile(outputFolder, [scriptName '.mat']))

disp(['End ' scriptName])

%******************************************************************
% Convergence Plot
%******************************************************************

close all
figure(1)
plot(dt_values, MaxError, ':o', 'LineWidth', 2)
xlabel('Time Step Size \Delta t')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
grid on

%%% End of UPFD script