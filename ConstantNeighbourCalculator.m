%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 02.02.2026                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%******************************************************************
%%%                ConstantNeighbourCalculator                  %%%
%******************************************************************
% Description:
%
% This function implements the Constant Neighbour (CNe) formula as
% described in our publication [3].
%
% It computes the predicted value of the solution vector considering
% only the linear diffusion part of the PDE, as formulated in
% Eq. (4) in [3].
%
%%% End of Section 0
%% Section 1: The Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%******************************************************************
% 📥 Input Arguments
%******************************************************************
% This function is designed to support multiple solver scripts
% (such as CNe, LNe, CLQ, etc.)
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
% This function supports multiple solver schemes. Therefore, the
% number and interpretation of output arguments depend on the
% solver script that calls this function.
%
%   U_Temp  – Solution vector obtained after advancing the input
%             solution U by one time step, dt, using the
%             constant-neighbour (CNe) scheme.
%
%             This vector represents the predicted state of the system
%             at time (time + dt), computed from the current solution U
%             while accounting only for the linear diffusion contribution.
%             The nonlinear reaction term is intentionally not included
%             at this stage.
%
%   a0      – It represents the aggregated influence of the neighboring
%             nodes of the node of interest i. Specifically, the summation
%             is taken over all neighbors j ∈ n(i), where n(i) denotes the
%             set of cells directly connected to node i.
%
%             In the theoretical formulation (see reference [3]),
%             this quantity corresponds to the term aᵢ defined in Eq. (3):
%
%                 aᵢ = ∑ⱼ∈n(i) mᵢⱼ · uⱼⁿ + Qᵢ
%
% The function identifies the calling solver internally and
% returns the appropriate number of output arguments accordingly.


%%% End of Section 1
%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function varargout = ConstantNeighbourCalculator(varargin)

%******************************************************************
% 📲 Caller Detection
%******************************************************************
caller = dbstack;
if length(caller) > 1
    caller_name = caller(2).name;
else
    error("ConstantNeighbourCalculator must be called from a script or function.");
end

%******************************************************************
% 🔁 Switch Based on Calling Scheme
%******************************************************************
% This function supports multiple solver scripts.
%
%  Inputs are the same for all callers.
%
%  Output depends on the solver:
%
%   ▪ If called from **CNe**:
%       → Returns: U_Temp
%
%   ▪ If called from **LNe**, **CLQ**, **CLQ2**, or **CLL**:
%       → Returns: U_Temp, a0
%
%******************************************************************

switch caller_name

    %========================================================
    % ▶️ Case 1: Called from CNe
    %========================================================
    case {'CNe','Hopscotch',  'LH_CNe_CNe'}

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
        U      = varargin{10};
        ee     = varargin{11};
        ee1    = varargin{12};
        b      = varargin{13};
        time   = varargin{14};
        dt     = varargin{15};
        Beta   = varargin{16};
        Gamma  = varargin{17};
        Delta  = varargin{18};

        % ----------------------------------------------------
        % Pre-Allocation
        % ----------------------------------------------------

        N   = Nx * Nz;
        a0  = zeros(N,1);
        U_auxiliary = zeros(N,1);


        Kappa = sqrt(4 * Beta * (1 + Delta));
        Sigma = (Kappa * Delta) / (4 * (1 + Delta));
        v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));

        % ----------------------------------------------------
        %  Core Calculations: Eq. (4) in [3]
        % ----------------------------------------------------

        for i = 1:N
            rx = rem(i, Nx);

            if (rx > 1 || rx < 1)
                a0(i) = a0(i) + Neb1(i) * U(i - 1);  % Left
            end
            if (rx > 0)
                a0(i) = a0(i) + Neb2(i) * U(i + 1);  % Right
            end
            if (i > Nx)
                a0(i) = a0(i) + Neb3(i) * U(i - Nx); % Upper
            end
            if (i <= Nx * (Nz - 1))
                a0(i) = a0(i) + Neb4(i) * U(i + Nx); % Lower
            end

            U_auxiliary(i) = U(i) * ee(i) + (a0(i) / b(i)) * ee1(i);
        end

        U_Temp = U_auxiliary;

        % ----------------------------------------------------
        %  Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        % Update boundary nodes to satisfy time-dependent
        % Dirichlet condition

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);
            U_Temp(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                (x_i - v * (time + dt) - x0))))^(1 / Delta);
        end

        % ----------------------------------------------------
        %  Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;

        %========================================================
        % ▶️ Case 2: Called from LNe, CLQ, CLQ2, or CLL
        %========================================================

    case {'LNe', 'CLQ', 'CLQ2', 'CLL',}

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
        U      = varargin{10};
        ee     = varargin{11};
        ee1    = varargin{12};
        b      = varargin{13};
        time   = varargin{14};
        dt     = varargin{15};
        Beta   = varargin{16};
        Gamma  = varargin{17};
        Delta  = varargin{18};

        % ----------------------------------------------------
        % Pre-Allocation
        % ----------------------------------------------------

        N   = Nx * Nz;
        a0  = zeros(N,1);
        U_auxiliary = zeros(N,1);


        Kappa = sqrt(4 * Beta * (1 + Delta));
        Sigma = (Kappa * Delta) / (4 * (1 + Delta));
        v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));

        % ----------------------------------------------------
        %  Core Calculations: Eq. (4) in [3]
        % ----------------------------------------------------

        for i = 1:N
            rx = rem(i, Nx);

            if (rx > 1 || rx < 1)
                a0(i) = a0(i) + Neb1(i) * U(i - 1);
            end
            if (rx > 0)
                a0(i) = a0(i) + Neb2(i) * U(i + 1);
            end
            if (i > Nx)
                a0(i) = a0(i) + Neb3(i) * U(i - Nx);
            end
            if (i <= Nx * (Nz - 1))
                a0(i) = a0(i) + Neb4(i) * U(i + Nx);
            end

            U_auxiliary(i) = U(i) * ee(i) + (a0(i) / b(i)) * ee1(i);
        end

        U_Temp = U_auxiliary;

        % ----------------------------------------------------
        %  Dirichlet Boundary Condition Update
        % ----------------------------------------------------

        % Update boundary nodes to satisfy time-dependent
        % Dirichlet condition

        borderNodes = [Border.Left; Border.Right; Border.Corners];

        for k = 1:length(borderNodes)
            i   = borderNodes(k);
            x_i = Node.coords(i, 1);
            U_Temp(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
                (x_i - v * (time + dt) - x0))))^(1 / Delta);
        end

        % ----------------------------------------------------
        %  Output Assignment
        % ----------------------------------------------------

        varargout{1} = U_Temp;
        varargout{2} = a0;

    otherwise
        error("Unknown caller '%s'. Please define input handling.", caller_name);
end

end % End of Function

%%% End of Section 2
