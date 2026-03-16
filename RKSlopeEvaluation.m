%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                         %%%
% Date    : 02.02.2026                                           %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com           %%%
%******************************************************************
%%%                RK Coefficient Calculator                    %%%
%******************************************************************
% Description:
%
% RKCoefficientCalculator evaluates the derivative of the system
% of ODEs at a given time and state.
%
% The function does NOT multiply the result by the timestep dt.
% The weighted derivative increments are returned and then
% multiplied by dt in the main solver to obtain k_i.

%%% End of Section 0
%% Section 1: The Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%******************************************************************
%%%                        INPUT                                %%%
%******************************************************************
%
% time                - Current simulation time
% U                   - Solution vector at this time level
% M1                  - system matrix resulting from discretizing Nagumo Equation
% x0                  - Initial location of the wave front or peak
%   Node              - structure variable that contains the grid node coordinates and
%                       their associated physical properties (e.g. capacity, diffusivity, etc.)
%  Border :           - structure variable contains a list of boundary node indices
% Beta, Gamma, Delta  - Parameters for the nonlinear reaction term

%******************************************************************
%%%                        OUTPUT                                %%%
%******************************************************************
%
% k        - Derivative of the state vector (RHS of ODE system)
%
% Note:
% This function computes the slope (k_i) used in RK methods.
% The result must be multiplied by dt outside this function.

%%% End of Section 1
%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%******************************************************************
%%%                  RK Slope Evaluation Function               %%%
%******************************************************************

function k = RKSlopeEvaluation(time, U, M1, x0, Node, Border, Beta, Gamma, Delta)


% Prevent direct execution
caller = dbstack;
if length(caller) <= 1
    error(['❌ This function cannot be run directly.' ...
        'It must be called from a Runge-Kutta solver script.' ...
        'Example: RK_Fehlenberg_Solver or similar.']);
end


% ----------------------------------------------------
% 🧮 Preallocation
% ----------------------------------------------------


Kappa = sqrt(4 * Beta * (1 + Delta));
Sigma = (Kappa * Delta) / (4 * (1 + Delta));
v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));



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


% Evaluate RHS of the ODE system

k = M1 * U + (Beta * U .* (1 - (U.^Delta)) .* ((U.^Delta) - Gamma));

end

%%% End of Section 2
