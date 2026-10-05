%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   Explicit Euler Method
%
%%% End of Section 0
%% Section 1: Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
%%%                        Import Data                          %%%
%******************************************************************

if numel(dbstack) <= 1
    clc;
end
close all;

disp('Start Eluer')
load DataForNumericalMethods
load myFile


%******************************************************************
%%% 📊 Memory Allocation                                       %%%
%******************************************************************

dt_values = zeros(Mh,1);          % Time step sizes
MaxError  = zeros(Mh,1);          % Max error at each refinement
RelativeMaxError = zeros(Mh,1);   % Relative error at each refinement
RunTime   = zeros(Mh,1);          % Runtime tracking
Tsim = tfin - t0;                 % Total simulation time interval

U  = zeros(N,1);                  % Solution vector

%%% End of Section 1
%% Section 2: Runge-Kutta Cooper_Verner Scheme
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
%%% 📲 Call ButcherTableau                                     %%%
%******************************************************************

% INPUT:
%   SchemeName          - Name of the selected Runge–Kutta method
%
% OUTPUT:
%   a                   - Matrix of stage coefficients
%   b                   - Weight vector used to advance the solution
%   c                   - Vector of normalized stage time locations
%
% The returned coefficients define the complete Butcher tableau
% of the chosen Runge–Kutta scheme and are used to construct the
% intermediate stages and the final time-step update.

%SchemeName = 'Euler';
%[a, b, c] = ButcherTableau(SchemeName);


%******************************************************************
%%%         Loop Over Different Time Step Sizes (Mh Cases)       %%%
%******************************************************************

for ih=1:1:Mh    % Mh: Number of time step sizes

    %========================================================
    % Preliminary calculations prior to applying the scheme
    %========================================================

    dt = (Tsim)/(2^(ih - 1));  % Time step for current refinement
    dt_values(ih, 1) = dt;

    fprintf('⏳ Explicit Euler Scheme: Time step iteration %d out of %d\n', ih, Mh);

    time = 0;     % Physical time
    U    = U0;    % Unknown Function in Nagumo Equation

    Kappa = sqrt(4 * Beta * (1 + Delta));
    Sigma = (Kappa * Delta) / (4 * (1 + Delta));
    v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));


    %========================================================
    % Apply Runge-Kutta  time-stepping scheme
    %========================================================

    tic    % Start timer for this time-step simulation

    while(time < Tsim)

        % ----------------------------------------------------
        %   Adjust Time Step to Avoid Overshoot
        % ----------------------------------------------------

        if((Tsim - time) <= dt)

            dt = min(dt, Tsim-time);
        end

        % ----------------------------------------------------
        %  📲 Calculate slope by RKSlopeEvaluation
        %         and apply Euler formula
        % ----------------------------------------------------
        % INPUT:
        %   time               - Time value at the beginning of the step
        %   U + Σ a(i,j) k_j   - Approximate solution at the beginning of
        %                        the current step
        %   M1                 - System matrix of the ODE.
        %   Beta, Gamma, Delta- Reaction parameters in Nagumo Equation
        %
        % OUTPUT:
        %   k                 - Scaled increment (Δt · RHS)

        k = dt * RKSlopeEvaluation(time, U, M1, x0, Node, Border, Beta, Gamma, Delta);
        U = U + k;
        time = time + dt; % time increment

        % ----------------------------------------------------
        % 🔒 Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);

            U(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                (x_i - v * (time) - x0))))^(1 / Delta);

        end

    end

    RunTime(ih) = toc;  % Record elapsed time for this simulation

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

save Euler
disp('End Explicit Euler')


close all
figure(1)

plot(dt_values(:),MaxError(:),':O', 'LineWidth', 2)
xlabel('Time Step Size \Deltat')
ylabel('Maximum Error ||U - U_{ref}||_\infty')
set(gca,'xScale','log')
set(gca,'yScale','log')
grid on
