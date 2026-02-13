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

%%% End of Section 0
%% Section 1: The Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%******************************************************************
% 📥 Input Arguments
%******************************************************************
% This function is designed to support multiple solver scripts
% (such as LNe, CLQ, etc.).
%
% Inputs
%   Border   : structure variable contains a list of boundary node indices:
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
% U_Pred : Vector containing the predicted values of the unknown
%            variable at time t + dt, obtained using the
%            Constant-Neighbour (CNe) Scheme.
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
% 🔹 If called from **LNe**:
%       → U_Temp : Solution vector obtained after advancing the input
%                  solution U by one time step, dt, using the
%                  Lineart-neighbour (LNe) scheme.
%
% 🔹 If called from **CLQ** or **CLQ2**:
%       → U_Temp : Solution vector obtained after advancing the input
%                  solution U by one time step, dt, using the
%                  Lineart-neighbour (LNe) scheme.
%       → Umid   : Solution vector obtained after advancing the input
%                  solution U by half time step, dt/2, using the
%                  Lineart-neighbour (LNe) scheme (used in higher-order schemes)
%
%%% End of Section 1
%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function varargout = LinearNeighbourCalculator(varargin)

%******************************************************************
% 📲 Caller Detection
%******************************************************************

caller = dbstack;

if length(caller) > 1
    caller_name = caller(2).name;
else
    error("LinearNeighbourCalculator must be called from a script or function, not executed directly.");
end

%******************************************************************
% 🔁 Switch Based on Calling Scheme
%******************************************************************

switch caller_name

    %========================================================
    % 🔧 Case 1: LNe Scheme
    %========================================================

    case 'LNe'

        % ----------------------------------------------------
        % Input Assignment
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
        U_Pred = varargin{10};
        U      = varargin{11};
        a0     = varargin{12};
        ee     = varargin{13};
        ee1    = varargin{14};
        b      = varargin{15};
        time   = varargin{16};
        dt     = varargin{17};
        Beta   = varargin{18};
        Gamma  = varargin{19};
        Delta  = varargin{20};

        % ----------------------------------------------------
        % Preallocation
        % ----------------------------------------------------

        N = Nx * Nz;
        Kappa  = sqrt(4 * Beta * (1 + Delta));
        Sigma  = (Kappa * Delta) / (4 * (1 + Delta));
        v      = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));
        U_auxiliary = zeros(N,1);

        % ----------------------------------------------------
        %  Core Calculations: Eq. (6) in [3]
        % ----------------------------------------------------

        for i = 1:N
            rx     = rem(i,Nx);
            tau    = 1 / b(i);
            a_pred = 0;

            if (rx>1 || rx<1)
                a_pred = a_pred + Neb1(i) * U_Pred(i - 1);
            end
            if (rx>0)
                a_pred = a_pred + Neb2(i) * U_Pred(i + 1);
            end
            if (i > Nx)
                a_pred = a_pred + Neb3(i) * U_Pred(i - Nx);
            end
            if (i <= Nx * (Nz - 1))
                a_pred = a_pred + Neb4(i) * U_Pred(i + Nx);
            end

            s = (a_pred - a0(i)) / dt;

            U_auxiliary(i) = U(i) * ee(i) + (a0(i) - s * tau) * ee1(i) * tau + s * dt * tau;
        end

        U_Temp = U_auxiliary;

        % ----------------------------------------------------
        % Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        % Update boundary nodes to satisfy time-dependent
        % Dirichlet condition.

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);
            U_Temp(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * (x_i - v * (time + dt) - x0))))^(1/Delta);
        end

        % ----------------------------------------------------
        % Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;

    %========================================================
    % 🔧 Case 2: CLQ and CLQ2 Schemes
    %========================================================

    case { 'CLQ', 'CLQ2'}

        % ----------------------------------------------------
        % Input Assignment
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
        U_Pred = varargin{10};
        U      = varargin{11};
        a0     = varargin{12};
        ee     = varargin{13};
        ee1    = varargin{14};
        emid   = varargin{15};
        emid1  = varargin{16};
        b      = varargin{17};
        time   = varargin{18};
        dt     = varargin{19};
        Beta   = varargin{20};
        Gamma  = varargin{21};
        Delta  = varargin{22};

        % ----------------------------------------------------
        % Preallocation
        % ----------------------------------------------------

        N = Nx * Nz;
        Kappa  = sqrt(4 * Beta * (1 + Delta));
        Sigma  = (Kappa * Delta) / (4 * (1 + Delta));
        v      = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));
        U_auxiliary    = zeros(N,1);
        Umid_auxiliary = zeros(N,1);

        % ----------------------------------------------------
        % Core Calculations: Eq. (6) in [3]
        % ----------------------------------------------------

        for i = 1:N
            rx     = rem(i,Nx);
            tau    = 1 / b(i);
            a_pred = 0;

            if (rx>1 || rx<1)
                a_pred = a_pred + Neb1(i) * U_Pred(i - 1);
            end
            if (rx>0)
                a_pred = a_pred + Neb2(i) * U_Pred(i + 1);
            end
            if (i > Nx)
                a_pred = a_pred + Neb3(i) * U_Pred(i - Nx);
            end
            if (i <= Nx * (Nz - 1))
                a_pred = a_pred + Neb4(i) * U_Pred(i + Nx);
            end

            s = (a_pred - a0(i)) / dt;

            U_auxiliary(i)    = U(i) * ee(i) + (a0(i) - s * tau) * ee1(i) * tau + s * dt * tau;
            Umid_auxiliary(i) = U(i) * emid(i) + (a0(i) - s * tau) * emid1(i) * tau + s * dt/2 * tau;
        end

        U_Temp = U_auxiliary;
        Umid   = Umid_auxiliary;

        % ----------------------------------------------------
        % Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        % Update boundary nodes to satisfy time-dependent
        % Dirichlet condition.

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);

            U_Temp(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * (x_i - v * (time + dt) - x0))))^(1/Delta);
            Umid(i)   = (Gamma / 2 * (1 + tanh(Sigma * Gamma * (x_i - v * (time + dt/2) - x0))))^(1/Delta);
        end

        % ----------------------------------------------------
        % Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;
        varargout{2} = Umid;

    otherwise
        error("Unknown caller '%s'. Please define input handling.", caller_name);
end

end % End of Function
%%% End of Section 2
