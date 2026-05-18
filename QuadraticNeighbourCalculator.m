%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 02.02.2026                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%-----------------------------------------------------------------
% Affiliation:                                                  %%%
%   Endre Kovács — University of Miskolc,                       %%%
%                  Institute of Physics and Electrical Eng.     %%%
%                                                               %%%
%   Mahmoud Saleh — Technical University of Munich (TUM),       %%%
%                     TUM School of Life Sciences               %%%
%                     BioPAT and Digitalization Group           %%%
%******************************************************************
%%%               QuadraticNeighbourCalculator                 %%%
%******************************************************************
% DESCRIPTION:
%
% This function performs the Quadratic Neighbour (CLQ) update step,
% as defined in Eq. (2.15) of reference [1].
%
% The function supports two stage types:
%
%   1) 'intermediate'
%      Used when another QuadraticNeighbourCalculator stage follows.
%      Returns:
%          U_Temp, Umid
%
%   2) 'final'
%      Used for the last QuadraticNeighbourCalculator stage.
%      Returns:
%          U_Temp
%
% Only the linear diffusion contribution is handled here.
% Nonlinear reaction terms are applied separately after this stage.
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
%       'intermediate' : computes U_Temp and Umid
%       'final'        : computes only U_Temp
%
% For 'intermediate':
%
%   QuadraticNeighbourCalculator('intermediate', Umid_Pred, U_Pred, U, a0, ...
%       Nx, Nz, ee, ee1, emid, emid1, b, dt, Neb1, Neb2, Neb3, Neb4)
%
% For 'final':
%
%   QuadraticNeighbourCalculator('final', Umid_Pred, U_Pred, U, a0, ...
%       Nx, Nz, ee, ee1, b, dt, Neb1, Neb2, Neb3, Neb4)
%
%******************************************************************
% 📤 Output Arguments
%******************************************************************
%
% For 'intermediate':
%
%   U_Temp : Full time-step quadratic update
%   Umid   : Midpoint quadratic update
%
% For 'final':
%
%   U_Temp : Full time-step quadratic update
%
%%% End of Section 1


%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function varargout = QuadraticNeighbourCalculator(varargin)

%******************************************************************
% 🔎 Stage Type Detection
%******************************************************************

stageType = varargin{1};

%******************************************************************
% 🔁 Switch Based on Stage Type
%******************************************************************

switch stageType

    %========================================================
    % 🔧 Case 1: Intermediate Quadratic Stage
    %========================================================

    case 'intermediateStage'

        % ----------------------------------------------------
        % Output Number Check
        % ----------------------------------------------------

        if nargout ~= 2
            error("Intermediate quadratic stage must return two outputs: U_Temp and Umid.");
        end

        % ----------------------------------------------------
        % 📥 Input Assignment
        % ----------------------------------------------------

        % Solution vectors
        Umid_Pred = varargin{2};
        U_Pred    = varargin{3};
        U         = varargin{4};

        % CNe/LNe coefficient
        a0        = varargin{5};

        % Grid dimensions
        Nx        = varargin{6};
        Nz        = varargin{7};

        % Time-integration coefficients
        ee        = varargin{8};
        ee1       = varargin{9};
        emid      = varargin{10};
        emid1     = varargin{11};
        b         = varargin{12};

        % Time-step size
        dt        = varargin{13};

        % Neighbour index vectors
        Neb1      = varargin{14};
        Neb2      = varargin{15};
        Neb3      = varargin{16};
        Neb4      = varargin{17};

        % ----------------------------------------------------
        % 🧮 Preallocation
        % ----------------------------------------------------

        N      = Nx * Nz;
        U_Temp = zeros(N,1);
        Umid   = zeros(N,1);

        % ----------------------------------------------------
        % 🔄 Core Computation Loop
        % ----------------------------------------------------

        for i = 1:N

            rx     = rem(i, Nx);
            a_pred = 0;
            a_mid  = 0;

            if (rx > 1 || rx < 1)
                a_pred = a_pred + Neb1(i) * U_Pred(i - 1);
                a_mid  = a_mid  + Neb1(i) * Umid_Pred(i - 1);
            end

            if (rx > 0)
                a_pred = a_pred + Neb2(i) * U_Pred(i + 1);
                a_mid  = a_mid  + Neb2(i) * Umid_Pred(i + 1);
            end

            if (i > Nx)
                a_pred = a_pred + Neb3(i) * U_Pred(i - Nx);
                a_mid  = a_mid  + Neb3(i) * Umid_Pred(i - Nx);
            end

            if (i <= Nx * (Nz - 1))
                a_pred = a_pred + Neb4(i) * U_Pred(i + Nx);
                a_mid  = a_mid  + Neb4(i) * Umid_Pred(i + Nx);
            end

            a1 = 2 * (a_mid - a0(i)) / dt;
            w  = 2 * ((a_pred - a0(i)) / dt - a1) / dt;
            s  = a1 - w * dt / 2;

            U_Temp(i) = U(i) * ee(i) + ...
                (ee1(i) * ((2 * w / b(i) - s) / b(i) + a0(i)) + ...
                dt * (w * (dt - 2 / b(i)) + s)) / b(i);

            Umid(i) = U(i) * emid(i) + ...
                (emid1(i) * ((2 * w / b(i) - s) / b(i) + a0(i)) + ...
                dt / 2 * (w * (dt / 2 - 2 / b(i)) + s)) / b(i);

        end

        % ----------------------------------------------------
        % 📤 Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;
        varargout{2} = Umid;


    %========================================================
    % 🔧 Case 2: Final Quadratic Stage
    %========================================================

    case 'FinalStage'

        % ----------------------------------------------------
        % Output Number Check
        % ----------------------------------------------------

        if nargout ~= 1
            error("Final quadratic stage must return one output: U_Temp.");
        end

        % ----------------------------------------------------
        % 📥 Input Assignment
        % ----------------------------------------------------

        % Solution vectors
        Umid_Pred = varargin{2};
        U_Pred    = varargin{3};
        U         = varargin{4};

        % CNe/LNe coefficient
        a0        = varargin{5};

        % Grid dimensions
        Nx        = varargin{6};
        Nz        = varargin{7};

        % Time-integration coefficients
        ee        = varargin{8};
        ee1       = varargin{9};
        b         = varargin{10};

        % Time-step size
        dt        = varargin{11};

        % Neighbour index vectors
        Neb1      = varargin{12};
        Neb2      = varargin{13};
        Neb3      = varargin{14};
        Neb4      = varargin{15};

        % ----------------------------------------------------
        % 🧮 Preallocation
        % ----------------------------------------------------

        N      = Nx * Nz;
        U_Temp = zeros(N,1);

        % ----------------------------------------------------
        % 🔄 Core Computation Loop
        % ----------------------------------------------------

        for i = 1:N

            rx     = rem(i, Nx);
            a_pred = 0;
            a_mid  = 0;

            if (rx > 1 || rx < 1)
                a_pred = a_pred + Neb1(i) * U_Pred(i - 1);
                a_mid  = a_mid  + Neb1(i) * Umid_Pred(i - 1);
            end

            if (rx > 0)
                a_pred = a_pred + Neb2(i) * U_Pred(i + 1);
                a_mid  = a_mid  + Neb2(i) * Umid_Pred(i + 1);
            end

            if (i > Nx)
                a_pred = a_pred + Neb3(i) * U_Pred(i - Nx);
                a_mid  = a_mid  + Neb3(i) * Umid_Pred(i - Nx);
            end

            if (i <= Nx * (Nz - 1))
                a_pred = a_pred + Neb4(i) * U_Pred(i + Nx);
                a_mid  = a_mid  + Neb4(i) * Umid_Pred(i + Nx);
            end

            a1 = 2 * (a_mid - a0(i)) / dt;
            w  = 2 * ((a_pred - a0(i)) / dt - a1) / dt;
            s  = a1 - w * dt / 2;

            U_Temp(i) = U(i) * ee(i) + ...
                (ee1(i) * ((2 * w / b(i) - s) / b(i) + a0(i)) + ...
                dt * (w * (dt - 2 / b(i)) + s)) / b(i);

        end

        % ----------------------------------------------------
        % 📤 Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;


    %========================================================
    % ❌ Unknown Stage Type
    %========================================================

    otherwise

        error("Unknown QuadraticNeighbourCalculator stage type: %s", stageType);

end

end

%%% End of Section 2