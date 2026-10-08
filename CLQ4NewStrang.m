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
%%%          Quadratic Neighbour Scheme with Strang Splitting      %%%
%%%                         (CLQ3Strang)                           %%%
%******************************************************************
% DESCRIPTION:
%
% The CLQ4 method is combined here with Strang splitting.
%
% The splitting sequence is:
%
%   1) Nonlinear reaction operator half-step
%   2) Full diffusion step using CLQ3
%   3) Nonlinear reaction operator half-step
%
%%% End of Section 0

%% ⚙️ Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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

Tsim = tfin - t0;

dt_values        = zeros(Mh,1);          % Time-step sizes
MaxError         = zeros(Mh,1);          % Maximum error at final time
RelativeMaxError = zeros(Mh,1);          % Relative Maximum error at final time
RunTime          = zeros(Mh,1);          % Runtime for each refinement

U  = zeros(N,1);                  % Solution vector
Mh = Mh - 4;

%%% End of Section 1

%% 🚀 Section 2: CLQ3 Scheme with Strang Splitting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for ih = 1:Mh

    dt = Tsim / (2^(ih - 1));
    dt_values(ih,1) = dt;

    fprintf('⏳ %s Scheme: Time step iteration %d out of %d\n', scriptName, ih, Mh);

    [Neb1, Neb2, Neb3, Neb4] = NeighbourCalculator(M1, Nx, Nz);

    [b, ee, emid, ee1, emid1] = ParametersCalculator(M1, N, dt);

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
        % 1) Nonlinear term: First Strang operator half-step
        % ----------------------------------------------------

        Ud = U .^Delta;
        U = U ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 2) .* (1 - Ud)) .^(1/Delta);

        % ----------------------------------------------------
        % 2) Diffusion term: full-step using CLQ3
        % ----------------------------------------------------

        % ----------------------------------------------------
        % 📲 Stage 1: Constant Neighbour Predictor
        % ----------------------------------------------------

        [U_Temp, a0] = ConstantNeighbourCalculator(U, Nx, Nz, ...
            ee, ee1, b, Neb1, Neb2, Neb3, Neb4);

        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, x0, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % 📲 Stage 2: Linear Neighbour Correction
        % ----------------------------------------------------

        [U_Temp, Umid] = LinearNeighbourCalculator('intermediateStage', U_Temp, U, a0, Nx, Nz, ...
            ee, ee1, emid, emid1, b, dt, Neb1, Neb2, Neb3, Neb4);

        Umid = ApplyBoundaryConditions(Umid, Border, Node, time + dt/2, x0, Beta, Gamma, Delta);
        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, x0, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % 📲 Stage 3: First Quadratic Neighbour Correction
        % ----------------------------------------------------

        [U_Temp, Umid] = QuadraticNeighbourCalculator('intermediateStage', Umid, U_Temp, U, a0, Nx, Nz, ...
            ee, ee1, emid, emid1, b, dt, Neb1, Neb2, Neb3, Neb4);

        Umid = ApplyBoundaryConditions(Umid, Border, Node, time + dt/2, x0, Beta, Gamma, Delta);
        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, x0, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % 📲 Stage 4: Second Quadratic Neighbour Correction
        % ----------------------------------------------------

        [U_Temp, Umid] = QuadraticNeighbourCalculator('intermediateStage', Umid, U_Temp, U, a0, Nx, Nz, ...
            ee, ee1, emid, emid1, b, dt, Neb1, Neb2, Neb3, Neb4);

        Umid = ApplyBoundaryConditions(Umid, Border, Node, time + dt/2, x0, Beta, Gamma, Delta);
        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, x0, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % 📲 Stage 5: Second Quadratic Neighbour Correction
        % ----------------------------------------------------

        [U_Temp, Umid] = QuadraticNeighbourCalculator('intermediateStage', Umid, U_Temp, U, a0, Nx, Nz, ...
            ee, ee1, emid, emid1, b, dt, Neb1, Neb2, Neb3, Neb4);

        Umid = ApplyBoundaryConditions(Umid, Border, Node, time + dt/2, x0, Beta, Gamma, Delta);
        U_Temp = ApplyBoundaryConditions(U_Temp, Border, Node, time + dt, x0, Beta, Gamma, Delta);

        % ----------------------------------------------------
        % 📲 Stage 6: Final Quadratic Neighbour Correction
        % ----------------------------------------------------

        U_Temp = QuadraticNeighbourCalculator('FinalStage', Umid, U_Temp, U, a0, Nx, Nz, ...
            ee, ee1, b, dt, Neb1, Neb2, Neb3, Neb4);

        % ----------------------------------------------------
        % 3) Nonlinear term: Second Strang operator half-step
        % ----------------------------------------------------

        Ud = U_Temp .^Delta;
        U = U_Temp ./ (Ud + exp(Delta * Beta * dt * (Gamma - Ud) / 2) .* (1 - Ud)) .^(1/Delta);

        time = time + dt;

        % ----------------------------------------------------
        % 🔒 Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        U = ApplyBoundaryConditions(U, Border, Node, time, x0, Beta, Gamma, Delta);

    end
    RunTime(ih)  = toc;
    MaxError(ih) = max(abs(U - BenchMarkSolution));
    RelativeMaxError(ih) = MaxError(ih) / max(abs(BenchMarkSolution - U0));

end

%%% End of Section 2

%% Section 3: Output and Visualization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

save(fullfile(outputFolder, [scriptName '.mat']))
disp(['End ' scriptName])

figure(1)
plot(dt_values(:), MaxError(:), ':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca, 'XScale', 'log')
set(gca, 'YScale', 'log')
grid on

%%% End of Section 3