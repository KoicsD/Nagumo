%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 02.02.2026                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%******************************************************************
%%%                ParametersCalculator                        %%%
%******************************************************************
% DESCRIPTION:
%
% This function computes the time-integration parameters used by the
% Constant Neighbour (CNe) method and its family.
%
% The calculated parameters appear in the exponential update formulas
% that define the numerical time-stepping behavior of these methods.
% Their physical interpretation and mathematical derivation are
% documented in the published works of the authors [1] and [3].
%
% The function supports different schemes by detecting the number of
% requested output arguments:
%
%   3 outputs → CNe / LNe type parameters
%   5 outputs → CLQ / CLQn type parameters
%
%%% End of Section 0

%% Section 1: Function Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% Input
%******************************************************************
%   M1   - system matrix resulting from discretizing Nagumo Equation
%   N    - Total number of grid points (nodes)
%   dt   - Time step size
%
%******************************************************************
% Output
%******************************************************************
%   b   : Decay rate vector (1/s)
%
%   ee  : Exponential decay factor at each node for a full time step.
%
%   ee1 : Complement to ee — that is: ee1(i) = 1 - exp(-b(i) * dt)
%
%   emid  : Exponential decay factor at each node for half time step.
%
%   emid1 : Complement to emid — that is:
%           emid1(i) = 1 - exp(-b(i) * dt / 2)
%
% This function returns either:
%
%   [b, ee, ee1]
%
% or:
%
%   [b, ee, emid, ee1, emid1]
%
% For full reference details, see Section 999 (References) in SystemSetUp.m script.

%%% End of Section 1

%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function varargout = ParametersCalculator(M1, N, dt)

%******************************************************************
% ✅ Output Number Check
%******************************************************************

if ~(nargout == 3 || nargout == 5)
    error('ParametersCalculator must return either 3 outputs [b, ee, ee1] or 5 outputs [b, ee, emid, ee1, emid1].');
end

%******************************************************************
% Pre-allocation
%******************************************************************

b   = zeros(N,1);
ee  = zeros(N,1);
ee1 = zeros(N,1);

if nargout == 5
    emid  = zeros(N,1);
    emid1 = zeros(N,1);
end

%******************************************************************
% Core Calculations
%******************************************************************

for i = 1:N

    b(i)  = -M1(i,i);
    bh    = b(i) * dt;

    ee(i)  = exp(-bh);
    ee1(i) = 1 - ee(i);

    % Use Taylor expansion for small bh to reduce
    % rounding error at small bh
    if bh < 0.01
        ee1(i) = 0;
        for s = 1:8
            ee1(i) = ee1(i) - (-1)^s * bh^s / factorial(s);
        end
    end

    % ----------------------------------------------------
    % Half-step parameters, required only for CLQ / CLQn
    % ----------------------------------------------------

    if nargout == 5

        emid(i)  = exp(-bh/2);
        emid1(i) = 1 - emid(i);

        % Use Taylor expansion for small bh/2 to reduce
        % rounding error at small bh
        if bh < 0.01
            emid1(i) = 0;
            for s = 1:8
                emid1(i) = emid1(i) - (-0.5)^s * bh^s / factorial(s);
            end
        end

    end

end

%******************************************************************
% Output Assignment
%******************************************************************

if nargout == 3

    varargout{1} = b;
    varargout{2} = ee;
    varargout{3} = ee1;

elseif nargout == 5

    varargout{1} = b;
    varargout{2} = ee;
    varargout{3} = emid;
    varargout{4} = ee1;
    varargout{5} = emid1;

end

end % End of Function

%%% End of Section 2