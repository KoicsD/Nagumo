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
% The function is designed to support multiple numerical schemes
% (e.g., CNe, LNe, CLQ, CLQ2, CLL). The appropriate parameter set
% is selected automatically based on the scheme that calls
% this function.

%%% End of Section 
%% Section 1: Function Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% Input
%******************************************************************
%   M1   - system matrix resulting from discretizing Nagumo Equation
%   N    - Total number of grid points (nodes)
%   dt   - Time step size
%
% Depending on the numerical scheme that calls this function,
% additional input parameters may be provided.
%
%******************************************************************
% Output
%******************************************************************
%   b   : Decay rate vector (1/s) — corresponds to 1/τ(i), where τ(i)
%         is characteristic time or time-constant of the cell defined by:
%
%           τ(i) = C_i / Σ_j∈n(i) R_ij
%
%         This value appears in Eq. (3) of the reference [3], and governs
%         the speed of local diffusion or heat dissipation.
%
%   ee  : Exponential decay factor at each node for a full time step.
%         Computed as: ee(i) = exp(-b(i) * dt)
%         It reflects how much of the previous state remains after diffusion.
%
%         This value appears in Eq. (4) of the reference [3]
%
%   ee1 : Complement to ee — that is: ee1(i) = 1 - exp(-b(i) * dt)
%
% 💡 These parameters are central to the explicit exponential formulation
%    used in the CNe (and CLQn) schemes. They enable stable and positivity-
%    preserving time-stepping.

% For full reference details, see Section 999 (References) in SystemSetUp.m script.

%%% End of Section 1
%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function varargout = ParametersCalculator(varargin)

%******************************************************************
% 🔎 Detect Caller Script
%******************************************************************
caller = dbstack;

if length(caller) > 1
    caller_name = caller(2).name;
else
    error("ParametersCalculator must be called from a script or function, not executed directly.");
end

%******************************************************************
% 🔄 Switch Based on Caller
%******************************************************************
switch caller_name

    %========================================================
    % ▶️ CNe Method
    %========================================================
    case {'CNe','Hopscotch',  'LH_CNe_CNe'}

        % ----------------------------------------------------
        % Input Parsing
        % ----------------------------------------------------
        M1 = varargin{1};
        N  = varargin{2};
        dt = varargin{3};

        % ----------------------------------------------------
        % Pre-allocation
        % ----------------------------------------------------
        b   = zeros(N,1);
        ee  = zeros(N,1);
        ee1 = zeros(N,1);

        % ----------------------------------------------------
        % Core Calculations
        % ----------------------------------------------------
        for i = 1:N

            b(i)    = -M1(i,i);
            bh      = b(i) * dt;

            ee(i)   = exp(-bh);
            ee1(i)  = 1 - ee(i);

            % Use Taylor expansion for small bh to reduce
            % rounding error at small bh
            if bh < 0.01
                ee1(i) = 0;
                for s = 1:8
                    ee1(i) = ee1(i) - (-1)^s * bh^s / factorial(s);
                end
            end

        end


        % ----------------------------------------------------
        % Output Assignment
        % ----------------------------------------------------
        varargout{1} = b;
        varargout{2} = ee;
        varargout{3} = ee1;

    %========================================================
    % ▶️ LNe Method
    %========================================================
    case 'LNe'

        % ----------------------------------------------------
        % Input Parsing
        % ----------------------------------------------------
        M1 = varargin{1};
        N  = varargin{2};
        dt = varargin{3};

        % ----------------------------------------------------
        % Pre-allocation
        % ----------------------------------------------------
        b   = zeros(N,1);
        ee  = zeros(N,1);
        ee1 = zeros(N,1);

        % ----------------------------------------------------
        % Core Calculations
        % ----------------------------------------------------
        for i = 1:N
            b(i)    = -M1(i,i);
            bh      = b(i) * dt;
            ee(i)   = exp(-bh);
            ee1(i)  = 1 - ee(i);

            % Use Taylor expansion for small bh to reduce
            % rounding error at small bh
            if bh < 0.01
                ee1(i) = 0;
                for s = 1:8
                    ee1(i) = ee1(i) - (-1)^s * bh^s / factorial(s);
                end
            end
        end

        % ----------------------------------------------------
        % Output Assignment
        % ----------------------------------------------------
        varargout{1} = b;
        varargout{2} = ee;
        varargout{3} = ee1;

    %========================================================
    % ▶️ CLQ Method
    %========================================================
    case 'CLQ'

        % ----------------------------------------------------
        % Input Parsing
        % ----------------------------------------------------
        M1 = varargin{1};
        N  = varargin{2};
        dt = varargin{3};

        % ----------------------------------------------------
        % Pre-allocation
        % ----------------------------------------------------
        b     = zeros(N,1);
        ee    = zeros(N,1);
        emid  = zeros(N,1);
        ee1   = zeros(N,1);
        emid1 = zeros(N,1);

        % ----------------------------------------------------
        % Core Calculations
        % ----------------------------------------------------
        for i = 1:N
            b(i)    = -M1(i,i);
            bh      = b(i) * dt;
            ee(i)   = exp(-bh);
            emid(i) = exp(-bh/2);
            ee1(i)   = 1 - ee(i);
            emid1(i) = 1 - emid(i);

            % Use Taylor expansion for small bh to reduce
            % rounding error at small bh
            if bh < 0.01
                ee1(i)   = 0;
                emid1(i) = 0;
                for s = 1:8
                    ee1(i)   = ee1(i) - (-1)^s * bh^s / factorial(s);
                    emid1(i) = emid1(i) - (-0.5)^s * bh^s / factorial(s);
                end
            end
        end

        % ----------------------------------------------------
        % Output Assignment
        % ----------------------------------------------------
        varargout{1} = b;
        varargout{2} = ee;
        varargout{3} = emid;
        varargout{4} = ee1;
        varargout{5} = emid1;

    %========================================================
    % ▶️ CLQ2 Method
    %========================================================
    case 'CLQ2'

        % (Identical to CLQ, structure repeated for clarity)

        % ----------------------------------------------------
        % Input Parsing
        % ----------------------------------------------------
        M1 = varargin{1};
        N  = varargin{2};
        dt = varargin{3};

        % ----------------------------------------------------
        % Pre-allocation
        % ----------------------------------------------------
        b     = zeros(N,1);
        ee    = zeros(N,1);
        emid  = zeros(N,1);
        ee1   = zeros(N,1);
        emid1 = zeros(N,1);

        % ----------------------------------------------------
        % Core Calculations
        % ----------------------------------------------------
        for i = 1:N
            b(i)    = -M1(i,i);
            bh      = b(i) * dt;
            ee(i)   = exp(-bh);
            emid(i) = exp(-bh/2);
            ee1(i)   = 1 - ee(i);
            emid1(i) = 1 - emid(i);

            % Use Taylor expansion for small bh to reduce
            % rounding error at small bh
            if bh < 0.01
                ee1(i)   = 0;
                emid1(i) = 0;
                for s = 1:8
                    ee1(i)   = ee1(i) - (-1)^s * bh^s / factorial(s);
                    emid1(i) = emid1(i) - (-0.5)^s * bh^s / factorial(s);
                end
            end
        end

        % ----------------------------------------------------
        % Output Assignment
        % ----------------------------------------------------
        varargout{1} = b;
        varargout{2} = ee;
        varargout{3} = emid;
        varargout{4} = ee1;
        varargout{5} = emid1;

    %========================================================
    % ▶️ CLL Method
    %========================================================
    case 'CLL'

        % ----------------------------------------------------
        % Input Parsing
        % ----------------------------------------------------
        M1 = varargin{1};
        N  = varargin{2};
        dt = varargin{3};
        p1 = varargin{4};
        p2 = varargin{5};
        p3 = varargin{6};

        % ----------------------------------------------------
        % Pre-allocation
        % ----------------------------------------------------
        b     = zeros(N,1);
        ee_p1 = zeros(N,1);
        ee_p2 = zeros(N,1);
        ee_p3 = zeros(N,1);
        ee1   = zeros(N,1);
        ee2   = zeros(N,1);
        ee3   = zeros(N,1);

        % ----------------------------------------------------
        % Core Calculations
        % ----------------------------------------------------
        for i = 1:N
            b(i)    = -M1(i,i);
            bh1     = b(i) * p1 * dt;
            bh2     = b(i) * p2 * dt;
            bh3     = b(i) * p3 * dt;

            ee_p1(i) = exp(-bh1);
            ee_p2(i) = exp(-bh2);
            ee_p3(i) = exp(-bh3);

            ee1(i) = 1 - ee_p1(i);
            ee2(i) = 1 - ee_p2(i);
            ee3(i) = 1 - ee_p3(i);
            
            % Use Taylor expansion for small bh to reduce
            % rounding error at small bh
            if bh1 < 0.01
                ee1(i) = 0;
                for s = 1:8
                    ee1(i) = ee1(i) - (-1)^s * bh1^s / factorial(s);
                end
            end

            if bh2 < 0.01
                ee2(i) = 0;
                for s = 1:8
                    ee2(i) = ee2(i) - (-1)^s * bh2^s / factorial(s);
                end
            end

            if bh3 < 0.01
                ee3(i) = 0;
                for s = 1:8
                    ee3(i) = ee3(i) - (-1)^s * bh3^s / factorial(s);
                end
            end
        end

        % ----------------------------------------------------
        % Output Assignment
        % ----------------------------------------------------
        varargout{1} = b;
        varargout{2} = ee_p1;
        varargout{3} = ee1;
        varargout{4} = ee_p2;
        varargout{5} = ee2;
        varargout{6} = ee_p3;
        varargout{7} = ee3;

    %========================================================
    % ❌ Unknown Caller
    %========================================================
    otherwise
        error("Unknown caller '%s'. Please define input handling.", caller_name);
end

end % End of Function

%%% End of Section 2
