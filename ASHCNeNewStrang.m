%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh
% Co-Author: Daniel Koics
%       using CodeCopilot on chatgpt.com
%       (mixed from CLCNeCNeNewStrang and ASHCNeNew)
%-----------------------------------------------------------------
%%%              Asymmetric-Hopscotch Scheme
%%%                    CNe / CNe Version
%%%                  with Strang Splitting
%******************************************************************
% DESCRIPTION:
%
% This script implements the Asymmetric-Hopscotch CNe-CNe method
% with Strang splitting.
%
% The time integration is performed as:
%
%   1) Nonlinear/operator half-step
%   2) Asymmetric-Hopscotch diffusion full-step:
%        - second checkerboard set: half-step
%        - first checkerboard set : full-step
%        - second checkerboard set: half-step
%   3) Nonlinear/operator half-step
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

%% Section 2: Asymmetric-Hopscotch CNe-CNe Scheme with Strang Splitting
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

    dt_original = Tsim / (2^(ih - 1));
    dt          = dt_original;

    dt_values(ih, 1) = dt_original;

    fprintf('⏳ %s Scheme: Time step iteration %d out of %d\n', ...
        scriptName, ih, Mh);

    [Neb1, Neb2, Neb3, Neb4] = NeighbourCalculator(M1, Nx, Nz);

    dt_half = dt / 2;

    [bh, eeh, ee1h] = ParametersCalculator(M1, N, dt_half);
    [b, ee, ee1]    = ParametersCalculator(M1, N, dt);

    U    = U0;


    tic

    for time = t0 : dt : tfin-dt

        %==========================================================
        % Stage 1: Half step for second odd nodes
        %          (with non-linearity for all nodes)
        %==========================================================

        % First strang step:
%         U = StrangOperatorStep( ...
%             U, Beta, Gamma, Delta, dt / 2);
        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 4) .* (1 - Ud)) .^(1/Delta);

        % Diffusion term:
        U = ConstantNeighbourCalculator_forSubSet( ...
            odd_nodes, U, Nx, Nz, ...
            eeh, ee1h, bh, ...
            Neb1, Neb2, Neb3, Neb4);

        % Second strang step:
%         U = StrangOperatorStep( ...
%             U, Beta, Gamma, Delta, dt / 2);
        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 4) .* (1 - Ud)) .^(1/Delta);

        % Boundary update:
        U = ApplyBoundaryConditions( ...
            U, Border, Node, time + dt / 2, BC);

        %==========================================================
        % Stage 2: Full-step for first even nodes
        %          (pure diffusion)
        %==========================================================

        % Diffusion term:
        U = ConstantNeighbourCalculator_forSubSet( ...
            even_nodes, U, Nx, Nz, ...
            ee, ee1, b, ...
            Neb1, Neb2, Neb3, Neb4);

        % Unnecessary to update boundaries before strang step...

        %==========================================================
        % Stage 3: Another half step for odd nodes
        %          (with non-linearity for all nodes)
        %==========================================================

        % First strang step:
%         U = StrangOperatorStep( ...
%             U, Beta, Gamma, Delta, dt / 2);
        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 4) .* (1 - Ud)) .^(1/Delta);
   
        % Boundary update before diffusion term:
        U = ApplyBoundaryConditions( ...
            U, Border, Node, time + dt, BC);

        % Diffusion term:
        U = ConstantNeighbourCalculator_forSubSet( ...
            odd_nodes, U, Nx, Nz, ...
            eeh, ee1h, bh, ...
            Neb1, Neb2, Neb3, Neb4);

        % Second strang step:
%         U = StrangOperatorStep( ...
%             U, Beta, Gamma, Delta, dt / 2);
        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 4) .* (1 - Ud)) .^(1/Delta);

        % Boundary update:
        U = ApplyBoundaryConditions( ...
            U, Border, Node, time + dt, BC);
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