%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 02.02.2026                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%******************************************************************
%%%                LinearNeighbourCalculator                    %%%
%******************************************************************
% DESCRIPTION:
%
% This function implements the Linear Neighbour (LNe) formula as
% described in our publication [3].
%
% It computes the predicted value of the solution vector considering
% only the linear diffusion part of the PDE, as formulated in
% Eq.(6) in [3].
%
% The function supports two stage types:
%
%   1) 'final'
%      Used when the LNe stage is the last diffusion stage.
%      Returns:
%          U_Temp
%
%   2) 'intermediate'
%      Used when another higher-order stage follows, such as CLQn.
%      Returns:
%          U_Temp, Umid
%
%%% End of Section 0


%% Section 1: The Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%******************************************************************
% 📥 Input Arguments
%******************************************************************
%
% First input:
%
%   stageType : character/string variable that determines the stage type
%
%       'final'        : computes only U_Temp
%       'intermediate' : computes U_Temp and Umid
%
% For 'final':
%
%   LinearNeighbourCalculator('final', U_Pred, U, a0, Nx, Nz, ...
%       ee, ee1, b, dt, Neb1, Neb2, Neb3, Neb4)
%
% For 'intermediate':
%
%   LinearNeighbourCalculator('intermediate', U_Pred, U, a0, Nx, Nz, ...
%       ee, ee1, emid, emid1, b, dt, Neb1, Neb2, Neb3, Neb4)
%
%******************************************************************
% 📤 Output Arguments
%******************************************************************
%
% For 'final':
%
%   U_Temp : Solution vector obtained after advancing the input
%            solution U by one time step, dt, using the
%            Linear-Neighbour (LNe) scheme.
%
% For 'intermediate':
%
%   U_Temp : Full time-step LNe update
%   Umid   : Half time-step LNe update, used by higher-order schemes
%
%%% End of Section 1


%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function varargout = LinearNeighbourCalculator(varargin)

%******************************************************************
% 🔎 Stage Type Detection
%******************************************************************

stageType = varargin{1};

%******************************************************************
% 🔁 Switch Based on Stage Type
%******************************************************************

switch stageType

    %========================================================
    % 🔧 Case 1: Final Linear Neighbour Stage
    %========================================================

    case 'FinalStage'
        % ----------------------------------------------------
        % Output Number Check
        % ----------------------------------------------------

        if nargout ~= 1
            error("Final LNe stage must return one output: U_Temp.");
        end

        % ----------------------------------------------------
        % Input Assignment
        % ----------------------------------------------------

        % Solution vectors
        U_Pred = varargin{2};
        U      = varargin{3};

        % CNe/LNe coefficient
        a0     = varargin{4};

        % Grid dimensions
        Nx     = varargin{5};
        Nz     = varargin{6};

        % Time-integration coefficients
        ee     = varargin{7};
        ee1    = varargin{8};
        b      = varargin{9};

        % Time-step size
        dt     = varargin{10};

        % Neighbour index vectors
        Neb1   = varargin{11};
        Neb2   = varargin{12};
        Neb3   = varargin{13};
        Neb4   = varargin{14};

        % ----------------------------------------------------
        % Preallocation
        % ----------------------------------------------------

        N      = Nx * Nz;
        U_Temp = zeros(N,1);

        % ----------------------------------------------------
        % Core Calculations: Eq. (6) in [3]
        % ----------------------------------------------------

        for i = 1:N

            rx     = rem(i,Nx);
            tau    = 1 / b(i);
            a_pred = 0;

            if (rx > 1 || rx < 1)
                a_pred = a_pred + Neb1(i) * U_Pred(i - 1);
            end

            if (rx > 0)
                a_pred = a_pred + Neb2(i) * U_Pred(i + 1);
            end

            if (i > Nx)
                a_pred = a_pred + Neb3(i) * U_Pred(i - Nx);
            end

            if (i <= Nx * (Nz - 1))
                a_pred = a_pred + Neb4(i) * U_Pred(i + Nx);
            end

            s = (a_pred - a0(i)) / dt;

            U_Temp(i) = U(i) * ee(i) + ...
                (a0(i) - s * tau) * ee1(i) * tau + ...
                s * dt * tau;

        end

        % ----------------------------------------------------
        % Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;


    %========================================================
    % 🔧 Case 2: Intermediate Linear Neighbour Stage
    %========================================================

    case 'intermediateStage'

        % ----------------------------------------------------
        % Output Number Check
        % ----------------------------------------------------

        if nargout ~= 2
            error("Intermediate LNe stage must return two outputs: U_Temp and Umid.");
        end

        % ----------------------------------------------------
        % Input Assignment
        % ----------------------------------------------------

        % Solution vectors
        U_Pred = varargin{2};
        U      = varargin{3};

        % CNe/LNe coefficient
        a0     = varargin{4};

        % Grid dimensions
        Nx     = varargin{5};
        Nz     = varargin{6};

        % Time-integration coefficients
        ee     = varargin{7};
        ee1    = varargin{8};
        emid   = varargin{9};
        emid1  = varargin{10};
        b      = varargin{11};

        % Time-step size
        dt     = varargin{12};

        % Neighbour index vectors
        Neb1   = varargin{13};
        Neb2   = varargin{14};
        Neb3   = varargin{15};
        Neb4   = varargin{16};

        % ----------------------------------------------------
        % Preallocation
        % ----------------------------------------------------

        N      = Nx * Nz;
        U_Temp = zeros(N,1);
        Umid   = zeros(N,1);

        % ----------------------------------------------------
        % Core Calculations: Eq. (6) in [3]
        % ----------------------------------------------------

        for i = 1:N

            rx     = rem(i,Nx);
            tau    = 1 / b(i);
            a_pred = 0;

            if (rx > 1 || rx < 1)
                a_pred = a_pred + Neb1(i) * U_Pred(i - 1);
            end

            if (rx > 0)
                a_pred = a_pred + Neb2(i) * U_Pred(i + 1);
            end

            if (i > Nx)
                a_pred = a_pred + Neb3(i) * U_Pred(i - Nx);
            end

            if (i <= Nx * (Nz - 1))
                a_pred = a_pred + Neb4(i) * U_Pred(i + Nx);
            end

            s = (a_pred - a0(i)) / dt;

            U_Temp(i) = U(i) * ee(i) + ...
                (a0(i) - s * tau) * ee1(i) * tau + ...
                s * dt * tau;

            Umid(i) = U(i) * emid(i) + ...
                (a0(i) - s * tau) * emid1(i) * tau + ...
                s * dt/2 * tau;

        end

        % ----------------------------------------------------
        % Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;
        varargout{2} = Umid;


    %========================================================
    % ❌ Unknown Stage Type
    %========================================================

    otherwise

        error("Unknown LinearNeighbourCalculator stage type: %s", stageType);

end

end % End of Function

%%% End of Section 2