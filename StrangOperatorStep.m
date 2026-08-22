%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 02.02.2026                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%******************************************************************
%%%                    StrangOperatorStep                       %%%
%******************************************************************
% Description:
%
% This function implements the nonlinear operator substep used in
% Strang-splitting-based time integration schemes.
%
% The function is written in a general form so that it can be reused
% by multiple solver scripts and, in future, extended to support
% operator substeps arising from different equations.
%
% Depending on the calling script, the function can apply different
% formulas while preserving a unified interface.
%
% The function receives the full time-step size dt and internally
% computes the corresponding Strang substep as a fraction of dt.
%
% In the classical Strang splitting setting, this fraction is 1/2,
% meaning:
%
%   operator half-step  +  linear full-step  +  operator half-step
%
%%% End of Section 0
%% Section 1: The Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%******************************************************************
% 📥 Input Arguments
%******************************************************************
%
% Inputs
%
%   Uold   : State vector before the operator update
%
%   Beta   : Coefficient beta in the governing equation
%
%   Gamma  : Coefficient gamma in the governing equation
%
%   Delta  : Coefficient delta in the governing equation
%
%   dt     : Full time-step size of the splitting scheme
%
%******************************************************************
% 📤 Output Arguments
%******************************************************************
%
%   Unew   : State vector after applying the operator substep
%
%            The formula used to compute this update depends on the
%            solver script that calls the function.
%
%%% End of Section 1
%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Unew = StrangOperatorStep(Uold, Beta, Gamma, Delta, dt)

%******************************************************************
% 📲 Caller Detection
%******************************************************************
caller = dbstack;
if length(caller) > 1
    caller_name = caller(2).name;
else
    error("StrangOperatorStep must be called from a script or function.");
end

%******************************************************************
% 🔍 Basic Input Check
%******************************************************************
%
% Some operator formulas may contain the term Uold.^(-Delta).
% Therefore, it is useful to warn the user if non-positive values
% are detected.

if any(Uold <= 0)
    warning(['StrangOperatorStep:NonPositiveInput', newline, ...
        'Some entries of Uold are non-positive. ', ...
        'Expressions such as Uold.^(-Delta) may become undefined or infinite.']);
end

%******************************************************************
% ⚙️ Strang Substep Ratio
%******************************************************************
%
% In the classical Strang splitting framework, the nonlinear operator
% is applied over half of the full time step. This ratio can be
% modified later if another operator-splitting design is introduced.

operatorSubstepFraction = 1 / 2;
dtSubstep = operatorSubstepFraction * dt;

%******************************************************************
% 🔁 Switch Based on Calling Scheme
%******************************************************************
%
% This function is designed to support multiple Strang-based solvers.
% Each solver can use its own operator formula if needed.

switch caller_name

    %========================================================
    % ▶️ Case 1: Strang-based schemes using closed-form exponential formula
    %========================================================
    case {'CNeNewStrang', 'CpCNewStrang', 'LNeNewStrang', 'CLQNewStrang', 'CLQ2NewStrang', 'CLQ3NewStrang', ...
          'HopscotchCNeCNeNewStrang', 'LHCNeCNeNewStrang', 'SHCNeNewStrang', 'ASHCNeNewStrang', 'UPFDNewStrang'}

        % ----------------------------------------------------
        % Closed-form operator update
        % ----------------------------------------------------
        %
        % Formula:
        %
        %   Unew = 1 / [ 1 + exp( Delta*(Gamma-Uold^Delta)*Beta*dtSubstep )
        %                * ( Uold^(-Delta) - 1 ) ]^(1/Delta)

        Unew = 1 ./ ( ...
            1 + exp( Delta .* (Gamma - Uold.^Delta) .* Beta .* dtSubstep ) ...
            .* ( Uold.^(-Delta) - 1 ) ...
            ).^(1 / Delta);

    %========================================================
    % ▶️ Case 2: Strang-based schemes using rational formula
    %========================================================
    case {'CNeOldStrang',  'CpCOldStrang', 'LNeOldStrang', 'CLQOldStrang', 'CLQ2OldStrang', 'CLQ3OldStrang'...
           'HopscotchCNeCNeOldStrang', 'LHCNeCNeOldStrang', 'SHCNeOldStrang', 'ASHCNeOldStrang', 'UPFDOldStrang' }

        % ----------------------------------------------------
        % Rational operator update based on Eq. (3.4)-type form
        % ----------------------------------------------------
        %
        % Formula:
        %
        %   Unew = Uold * [1 + Beta*dtSubstep*(1+Gamma)*Uold^Delta]
        %                / [1 + Beta*dtSubstep*(Gamma + Uold^(2*Delta))]

        Unew = Uold .* ( ...
            1 + Beta .* dtSubstep .* (1 + Gamma) .* Uold.^Delta ) ...
            ./ ( ...
            1 + Beta .* dtSubstep .* (Gamma + Uold.^(2 * Delta)) );

    %========================================================
    % ▶️ Default Case
    %========================================================
    otherwise
        error("Unknown caller '%s'. Please define its operator formula in StrangOperatorStep.", caller_name);
end

end % End of Function

%%% End of Section 2