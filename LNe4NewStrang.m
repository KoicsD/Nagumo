%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                           %%%
% Date    : 02.02.2026                                             %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com             %%%
%******************************************************************
%%%           3-stage Linear Neighbour Scheme (LNe)                %%%
%%%                    with Strang Splitting                       %%%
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

%========================================================
% Simulation Time Setup
%========================================================

Tsim = tfin - t0;

%========================================================
% Memory Allocation
%========================================================

dt_values        = zeros(Mh,1);          % Time-step sizes
MaxError         = zeros(Mh,1);          % Maximum error at final time
RelativeMaxError = zeros(Mh,1);          % Relative Maximum error at final time
RunTime          = zeros(Mh,1);          % Runtime for each refinement

U  = zeros(N,1);                  % Solution vector

%% Section 2: LNe Scheme with Strang Splitting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for ih = 4:Mh

    dt = Tsim / (2^(ih - 1));
    dt_values(ih,1) = dt;

    fprintf('⏳ %s Scheme: Time step iteration %d out of %d\n', scriptName, ih, Mh);

    [Neb1, Neb2, Neb3, Neb4] = NeighbourCalculator(M1, Nx, Nz);

    [b, ee, ee1] = ParametersCalculator(M1, N, dt);

    time = 0;
    U    = U0;

    tic

    while (time < Tsim)

        % ----------------------------------------------------
        % Adjust time-step to avoid exceeding final time
        % ----------------------------------------------------

        if (Tsim - time) <= dt
            dt = Tsim - time;
            [b, ee, ee1] = ParametersCalculator(M1, N, dt);
        end

        % ----------------------------------------------------
        % 1) Nonlinear term: First Strang operator half-step
        % ----------------------------------------------------

        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 2) .* (1 - Ud)) .^(1/Delta);

        % ----------------------------------------------------
        % 2) Diffusion term: full-step using LNe
        % ----------------------------------------------------
        % Stage 1: Constant Neighbour Predictor

        [U_Temp, a0] = ConstantNeighbourCalculator(U, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, BC);

        % Stage 2: Linear Neighbour Correction

        U_Temp = LinearNeighbourCalculator('FinalStage', U_Temp, U, a0, Nx, Nz, ... % 'FinalStage' only means: 
            ee, ee1, b, dt, Neb1, Neb2, Neb3, Neb4);                                %  no need of midpoint value

        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, BC);

        % Stage 3: Linear Neighbour Correction

        U_Temp = LinearNeighbourCalculator('FinalStage', U_Temp, U, a0, Nx, Nz, ... % 'FinalStage' only means: 
            ee, ee1, b, dt, Neb1, Neb2, Neb3, Neb4);                                %  no need of midpoint value

        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, BC);

        % Stage 4: Final Linear Neighbour Correction

        U_Temp = LinearNeighbourCalculator('FinalStage', U_Temp, U, a0, Nx, Nz, ...
            ee, ee1, b, dt, Neb1, Neb2, Neb3, Neb4);

        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, BC);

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

%% Section 3: Save Results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

save(fullfile(outputFolder, [scriptName '.mat']), ...
    "Lx", "Lz", "Nx", "Nz", "t0", "tfin", "Mh", ...
    "dt_values", "RunTime", "MaxError", "RelativeMaxError")
disp(['End ' scriptName])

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