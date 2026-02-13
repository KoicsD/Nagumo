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
%******************************************************************
%%%               QuadraticNeighbourCalculator                 %%%
%******************************************************************
% DESCRIPTION:
%
% This function performs the Quadratic Neighbour (CLQ) update step,
% as defined in Eq. (2.15) of reference [1]. It is part of a multi-stage
% explicit time-integration framework for solving linear and nonlinear
% diffusion systems.
%
% The method uses a **quadratic reconstruction**, which requires 
% three values states of the unknown variable:
%
%     - U(t)        : The current state at time t
%     - Umid_Pred   : A predicted value at intermediate time t + Δt/2
%     - U_Pred      : A predicted value at the end of the interval, t + Δt
%
% These predicted states must be computed by a preceding scheme:
%
% 🔹 In **CLQ**, the predictor is the Linear Neighbour (LNe) scheme.
%
% 🔹 In **CLQ2**, both predictions (Umid_Pred and U_Pred) are produced
%    by a previous call to the CLQ update itself.
%
% The function is reused in multiple stages depending on the solver:
%
%   ▸ In CLQ: It is used as a single third-stage update.
%   ▸ In CLQ2: It is called twice — first to compute updated predictions,
%              then again to refine the final solution.
%
% Only the **linear diffusion** contribution is handled here.
% Nonlinear reaction terms are applied separately after this stage.
%
% The function internally detects the number of requested outputs and
% avoids computing intermediate values (Umid) unless needed.


%%% End of Section 0
%% Section 1: The Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%******************************************************************
% 📥 Input Arguments
%******************************************************************
% This function is designed to support multiple solver scripts
% (CLQ, CLQ2).
%
% Inputs
%   Border: structure variable contains a list of boundary node indices:
%   Border.Corners : List of the 4 corner node indices
%   Border.Left    : List of left edge node indices (excluding corners)
%   Border.Right   : List of right edge node indices (excluding corners)
%   Border.Upper   : List of upper edge node indices (excluding corners)
%   Border.Lower   : List of lower edge node indices (excluding corners)
%
%   Node     : structure variable that contains the grid node coordinates and
%            their associated physical properties
%            (e.g. capacity, diffusivity, etc.)
%
%   x0       : Initial location of the wave front or peak
%
%   Nx, Nz   : Number of nodes in the x and z directions, respectively.
%
%   Neb1 : Vector of Left neighbor indices for each node
%   Neb2 : Vector of Right neighbor indices for each node
%   Neb3 : Vector of neighbor indices for each node
%   Neb4 : Vector of neighbor indices for each node
%
%   U    : State vector of the unknown variable at the current
%          simulation time t.
%          It provides the starting values for the update over
%          the interval [t, t + dt].
%
% U_Pred : Vector containing the predicted values of the unknown variable
%          at time t + dt:
%          ▸ If the caller is CLQ → U_Pred is computed using the LNe scheme.
%          ▸ If the caller is CLQ2 → U_Pred is computed using the CLQ scheme.
%
% Umid_Pred   : Vector containing the predicted values of the unknown variable
%              at time t + dt/2:
%              ▸ If the caller is CLQ → Umid_Pred is computed using the LNe scheme.
%              ▸ If the caller is CLQ2 → Umid_Pred is computed using the CLQ scheme.
%
%   a0   : It represents the aggregated influence of the neighboring
%             nodes of the node of interest i. Specifically, the summation
%             is taken over all neighbors j ∈ n(i), where n(i) denotes the
%             set of cells directly connected to node i.
%
%             In the theoretical formulation (see reference [3]),
%             this quantity corresponds to the term aᵢ defined in Eq. (3):
%
%                 aᵢ = ∑ⱼ∈n(i) mᵢⱼ · uⱼⁿ + Qᵢ
%
%   ee   : Exponential decay factor at each node for a full time step.
%         Computed as: ee(i) = exp(-b(i) * dt)
%         It reflects how much of the previous state remains after diffusion.
%
%         This value appears in Eq. (4) of the reference [3]
%
%   ee1  : Complement to ee — that is: ee1(i) = 1 - exp(-b(i) * dt)
%
%   b    : Decay rate vector (1/s) — corresponds to 1/τ(i), where τ(i)
%         is characteristic time or time-constant of the cell defined by:
%
%           τ(i) = C_i / Σ_j∈n(i) R_ij
%
%         This value appears in Eq. (3) of the reference [3], and governs
%         the speed of local diffusion or heat dissipation.
%
%   time  : Current simulation time
%   dt    : Time step size
%
%   Beta, Gamma, Delta : Coefficients in Nagumo Equation
%

%******************************************************************
% 📤 Output Arguments
%******************************************************************
% Output depends on the calling scheme:
%
% 🔹 If called from **CLQ**:
%       → U_Temp : Solution vector obtained after advancing the input
%                  solution U by one time step, dt, using the
%                  Constant-Linear-Quadratic (CLQ) Scheme.
%
% 🔹 If called from **CLQ2**:
%       → U_Temp : Solution vector obtained after advancing the input
%                  solution U by one time step, dt, using the
%                  Constant-Linear-Quadratic (CLQ) Scheme.
%       → Umid   : Solution vector obtained after advancing the input
%                  solution U by one time step, dt/2, using the
%                  Constant-Linear-Quadratic (CLQ) Scheme.

%%% End of Section 1

%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function varargout = QuadraticNeighbourCalculator(varargin)

%******************************************************************
% 📲 Caller Detection
%******************************************************************

caller = dbstack;

if length(caller) > 1
    caller_name = caller(2).name;
else
    error("QuadraticNeighbourCalculator must be called from a script or function, not executed directly.");
end

%******************************************************************
% 🔁 Switch Based on Calling Scheme
%******************************************************************

switch caller_name

    %========================================================
    % 🔧 Case 1: CLQ Scheme
    %========================================================
    case 'CLQ'

        % ----------------------------------------------------
        % 📥 Input Assignment
        % ----------------------------------------------------

        Border = varargin{1};
        Node   = varargin{2};
        x0     = varargin{3};

        Nx     = varargin{4};
        Nz     = varargin{5};
        Neb1   = varargin{6};
        Neb2   = varargin{7};
        Neb3   = varargin{8};
        Neb4   = varargin{9};

        Umid_Pred   = varargin{10};
        U_Pred      = varargin{11};
        U           = varargin{12};

        a0     = varargin{13};
        ee     = varargin{14};
        ee1    = varargin{15};
        b      = varargin{16};

        time   = varargin{17};
        dt     = varargin{18};
        Beta   = varargin{19};
        Gamma  = varargin{20};
        Delta  = varargin{21};

        % ----------------------------------------------------
        % 🧮 Preallocation
        % ----------------------------------------------------

        N     = Nx * Nz;
        Kappa = sqrt(4 * Beta * (1 + Delta));
        Sigma = (Kappa * Delta) / (4 * (1 + Delta));
        v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));

        U_auxiliary    = zeros(N, 1);

        % ----------------------------------------------------
        % 🔄 Core Computation Loop (Full + Mid Step)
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

            U_auxiliary(i) = U(i) * ee(i) + ...
                (ee1(i) * ((2 * w / b(i) - s) / b(i) + a0(i)) + ...
                dt * (w * (dt - 2 / b(i)) + s)) / b(i);

        end

        U_Temp = U_auxiliary;


        % ----------------------------------------------------
        % 🔒 Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);

            U_Temp(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                (x_i - v * (time + dt) - x0))))^(1 / Delta);

        end

        % ----------------------------------------------------
        % 📤 Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;

        %========================================================
        % 🔧 Case 2: CLQ2 Scheme
        %========================================================
    case 'CLQ2'

        % ----------------------------------------------------
        % 📥 Input Assignment
        % ----------------------------------------------------

        Border = varargin{1};
        Node   = varargin{2};
        x0     = varargin{3};

        Nx     = varargin{4};
        Nz     = varargin{5};
        Neb1   = varargin{6};
        Neb2   = varargin{7};
        Neb3   = varargin{8};
        Neb4   = varargin{9};

        Umid_Pred   = varargin{10};
        U_Pred      = varargin{11};
        U           = varargin{12};

        a0     = varargin{13};
        ee     = varargin{14};
        ee1    = varargin{15};
        emid   = varargin{16};
        emid1  = varargin{17};
        b      = varargin{18};

        time   = varargin{19};
        dt     = varargin{20};
        Beta   = varargin{21};
        Gamma  = varargin{22};
        Delta  = varargin{23};

        % ----------------------------------------------------
        % 🧮 Preallocation
        % ----------------------------------------------------

        N     = Nx * Nz;
        Kappa = sqrt(4 * Beta * (1 + Delta));
        Sigma = (Kappa * Delta) / (4 * (1 + Delta));
        v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));

        U_auxiliary    = zeros(N, 1);

        % If two outputs are requested, also preallocate Umid
        if nargout == 2
            Umid_auxiliary = zeros(N, 1);
        end

        % ----------------------------------------------------
        % 🔄 Core Computation Loop (Full + Mid Step)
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

            U_auxiliary(i) = U(i) * ee(i) + ...
                (ee1(i) * ((2 * w / b(i) - s) / b(i) + a0(i)) + ...
                dt * (w * (dt - 2 / b(i)) + s)) / b(i);



            if nargout == 2

                Umid_auxiliary(i) = U(i) * emid(i) + ...
                    (emid1(i) * ((2 * w / b(i) - s) / b(i) + a0(i)) + ...
                    dt / 2 * (w * (dt / 2 - 2 / b(i)) + s)) / b(i);
            end
        end

        U_Temp = U_auxiliary;

        if nargout == 2

            Umid = Umid_auxiliary;
        end

        % ----------------------------------------------------
        % 🔒 Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);

            U_Temp(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                (x_i - v * (time + dt) - x0))))^(1 / Delta);

            if nargout == 2
                Umid(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                    (x_i - v * (time + dt/2) - x0))))^(1 / Delta);
            end
        end

        % ----------------------------------------------------
        % 📤 Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;

        if nargout == 2
            varargout{2} = Umid;
        end

        %========================================================
        % ❌ Unknown Caller
        %========================================================
    otherwise
        error("QuadraticNeighbourCalculator was called by an unknown script: %s", caller_name);
end

end

%%% End of Section 2
