%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh
% Co-Author: Daniel Koics
%       using CodeCopilot on chatgpt.com
%       (mixed from CLCNeCNeNewStrang and ASHCNeNew)
%-----------------------------------------------------------------
%%%                 Leapfrog-Hopscotch Scheme
%%%                    CNe / CNe Version
%******************************************************************
% DESCRIPTION:
%
% This script implements the LeapFrog-Hopscotch CNe-CNe method
% without Strang splitting.
%
% The checkerboard diffusion stages follow the Leapfrog structure:
%
%   Initial:
%       first set  -> half-step
%       second set -> full-step
%
%   Interior:
%       first set  -> full-step
%       second set -> full-step
%
%   Final:
%       first set  -> half-step
%
% The nonlinear contribution is applied once per full physical
% time-step.
%
%%% End of Section 0

%% Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if numel(dbstack) <= 1
    clc;
end
close all;

scriptName = mfilename;

outputFolder = fullfile(pwd, 'SavedResults');

if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

load(fullfile(outputFolder, 'DataForNumericalMethods.mat'))
load(fullfile(outputFolder, 'myFile.mat'))

disp(['Start ' scriptName])

Tsim = tfin - t0;

dt_values        = zeros(Mh, 1);
MaxError         = zeros(Mh, 1);
RelativeMaxError = zeros(Mh, 1);
RunTime          = zeros(Mh, 1);

U = zeros(N, 1);

%%% End of Section 1

%% Section 2: LeapFrog-Hopscotch CNe-CNe Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% Checkerboard Splitting
%******************************************************************

even_nodes = [];
odd_nodes  = [];

for k = 1:N

    ix = mod(k - 1, Nx) + 1;
    iz = floor((k - 1) / Nx) + 1;

    if mod(ix + iz, 2) == 0
        even_nodes = [even_nodes; k];
    else
        odd_nodes = [odd_nodes; k];
    end

end

%******************************************************************
% Loop over time-step refinements
%******************************************************************

for ih = 1:Mh

    dt = Tsim / (2^(ih - 1));

    dt_values(ih, 1) = dt;

    fprintf('⏳ %s Scheme: Time step iteration %d out of %d\n', ...
        scriptName, ih, Mh);

    [Neb1, Neb2, Neb3, Neb4] = NeighbourCalculator(M1, Nx, Nz);

    dt_half = dt / 2;

    [b, ee, ee1]       = ParametersCalculator(M1, N, dt);
    [bh, eeh, ee1h]    = ParametersCalculator(M1, N, dt_half);

    first_set  = even_nodes;
    second_set = odd_nodes;

    U = U0;

    numberOfSteps = round(Tsim / dt);

    tic

    %==============================================================
    % Initial half Leapfrog stage
    %==============================================================

    U = ConstantNeighbourCalculator_forSubSet( ...
        first_set, U, Nx, Nz, ...
        eeh, ee1h, bh, ...
        Neb1, Neb2, Neb3, Neb4);

    U = ApplyBoundaryConditions( ...
        U, Border, Node, t0 + dt / 2, BC);

    %==============================================================
    % First full update of second checkerboard set
    %==============================================================

    U = ConstantNeighbourCalculator_forSubSet( ...
        second_set, U, Nx, Nz, ...
        ee, ee1, b, ...
        Neb1, Neb2, Neb3, Neb4);

    %==============================================================
    % Nonlinear contribution for first physical time-step
    %==============================================================

    U = 1 ./ ( ...
        1 + exp( ...
            Delta .* (Gamma - U.^Delta) .* Beta .* dt) ...
        .* (U.^(-Delta) - 1) ...
        ).^(1 / Delta);

    U = ApplyBoundaryConditions( ...
        U, Border, Node, t0 + dt, BC);

    %==============================================================
    % Interior Leapfrog stages
    %==============================================================

    for step = 2:numberOfSteps

        currentTime = t0 + (step - 1) * dt;

        U = ConstantNeighbourCalculator_forSubSet( ...
            first_set, U, Nx, Nz, ...
            ee, ee1, b, ...
            Neb1, Neb2, Neb3, Neb4);

        U = ApplyBoundaryConditions( ...
            U, Border, Node, currentTime + dt / 2, BC);

        U = ConstantNeighbourCalculator_forSubSet( ...
            second_set, U, Nx, Nz, ...
            ee, ee1, b, ...
            Neb1, Neb2, Neb3, Neb4);

        U = 1 ./ ( ...
            1 + exp( ...
                Delta .* (Gamma - U.^Delta) .* Beta .* dt) ...
            .* (U.^(-Delta) - 1) ...
            ).^(1 / Delta);

        U = ApplyBoundaryConditions( ...
            U, Border, Node, currentTime + dt, BC);

    end

    %==============================================================
    % Final half Leapfrog stage
    %==============================================================

    U = ConstantNeighbourCalculator_forSubSet( ...
        first_set, U, Nx, Nz, ...
        eeh, ee1h, bh, ...
        Neb1, Neb2, Neb3, Neb4);

    U = ApplyBoundaryConditions( ...
        U, Border, Node, tfin, BC);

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
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
grid on

%%% End of Section 4