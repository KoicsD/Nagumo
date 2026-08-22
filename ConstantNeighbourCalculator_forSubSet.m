%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 21.08.2026                                          %%%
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
% This function also supports the Constant Predictor-Corrector (CpC)
% scheme by allowing the center vector and neighbour vector to be
% different.
%
%%% End of Section 0
%% Section 1: The Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%******************************************************************
% 📥 Input Arguments
%******************************************************************
% This function is designed to support multiple solver scripts
% (such as CNe, LNe, CLQ, CpC, etc.)
%
% Inputs for standard CNe mode:
%
%   subscript   : Vector of indices containing cell subscripts to perform
%                   the calculation on
%
%   U           : State vector of the unknown variable at the current
%                   simulation time t.
%
%   Nx, Nz   : Number of nodes in the x and z directions, respectively.
%
%   ee   : Exponential decay factor at each node for one time step.
%
%   ee1  : Complement to ee — that is: ee1(i) = 1 - exp(-b(i) * dt)
%
%   b    : Decay rate vector (1/s)
%
%   Neb1 : Vector of Left neighbor coefficients for each node
%   Neb2 : Vector of Right neighbor coefficients for each node
%   Neb3 : Vector of Upper neighbor coefficients for each node
%   Neb4 : Vector of Lower neighbor coefficients for each node
%
% Inputs for CpC mode:
%
%   subscript   : Vector of indices containing cell subscripts to perform
%                   the calculation on
%
%   Ucenter   : State vector used in the center contribution
%
%   Uneighbor : State vector used in the neighbour contribution
%
% In this case, the function is called as:
%
%   ConstantNeighbourCalculator(Ucenter, Uneighbor, Nx, Nz, ...
%       ee, ee1, b, Neb1, Neb2, Neb3, Neb4)
%
%******************************************************************
% 📤 Output Arguments
%******************************************************************
%   U_Temp  – Solution vector obtained using the constant-neighbour
%             scheme.
%
%   a0      – Aggregated influence of neighboring nodes.
%
% This function can return either:
%
%   U_Temp
%
% or:
%
%   U_Temp, a0
%
%%% End of Section 1
%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function varargout = ConstantNeighbourCalculator_forSubSet(varargin)

%******************************************************************
% ✅ Output Number Check
%******************************************************************

if nargout > 2
    error('ConstantNeighbourCalculator returns at most two outputs: U_Temp and a0.');
end

%******************************************************************
% ✅ Input Number Check
%******************************************************************

if nargin ~= 11 && nargin ~= 12
    error('ConstantNeighbourCalculator_forSubSet requires either 11 inputs for CNe mode or 12 inputs for CpC mode.');
end

%******************************************************************
% 📥 Input Assignment
%******************************************************************

if nargin == 11

    subscript = varargin{1};
    Ucenter   = varargin{2};
    Uneighbor = varargin{2};
    Nx        = varargin{3};
    Nz        = varargin{4};
    ee        = varargin{5};
    ee1       = varargin{6};
    b         = varargin{7};
    Neb1      = varargin{8};
    Neb2      = varargin{9};
    Neb3      = varargin{10};
    Neb4      = varargin{11};

elseif nargin == 12

    subscript = varargin{1};
    Ucenter   = varargin{2};
    Uneighbor = varargin{3};
    Nx        = varargin{4};
    Nz        = varargin{5};
    ee        = varargin{6};
    ee1       = varargin{7};
    b         = varargin{8};
    Neb1      = varargin{9};
    Neb2      = varargin{10};
    Neb3      = varargin{11};
    Neb4      = varargin{12};

end

%******************************************************************
% 📊 Pre-Allocation
%******************************************************************

N      = Nx * Nz;
% assert(isequal(size(Ucenter), [N, 1]), "Ucenter must be a column with Nx*Nz elements")
a0     = zeros(N,1);
U_Temp = Ucenter;

%******************************************************************
% ⚙️ Core Calculations: Eq. (4) in [3]
%******************************************************************

for i = reshape(subscript, 1, numel(subscript))

    rx = rem(i, Nx);

    if rx ~= 1
        a0(i) = a0(i) + Neb1(i) * Uneighbor(i - 1);  % Left
    end

    if rx ~= 0
        a0(i) = a0(i) + Neb2(i) * Uneighbor(i + 1);  % Right
    end

    if i > Nx
        a0(i) = a0(i) + Neb3(i) * Uneighbor(i - Nx); % Upper
    end

    if i <= Nx * (Nz - 1)
        a0(i) = a0(i) + Neb4(i) * Uneighbor(i + Nx); % Lower
    end

    U_Temp(i) = Ucenter(i) * ee(i) + (a0(i) / b(i)) * ee1(i);

end

%******************************************************************
% 📤 Output Assignment
%******************************************************************

varargout{1} = U_Temp;

if nargout == 2
    varargout{2} = a0;
end

end % End of Function

%%% End of Section 2