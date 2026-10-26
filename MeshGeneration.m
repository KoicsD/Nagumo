%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                         %%%
% Date    : 27.01.2026                                           %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com           %%%
%******************************************************************
%%%                   Mesh Generation Function                   %%%
%******************************************************************
% DESCRIPTION:
%
% This function generates the computational mesh and initializes the
% required data structures. The tasks include:
%   1. Dividing the domain and defining node coordinates.
%   2. Assigning material properties..
%   3. Constructing the system matrix M1 for the spatially discretized PDE equation.
%
%******************************************************************
% INPUTS:
%   t0                 - Initial Time
%   dx                 - Spatial step size in x-direction
%   dz                 - Spatial step size in z-direction
%   Nx                 - Number of grid points along x
%   Nz                 - Number of grid points along z
%   MaterialOption     - Material selection flag (specifies properties)
%
% OUTPUTS:
%   Node.coord     - Node coordinates
%   Node.c         - Specific heat
%   Node.R         - Thermal resistance
%   Node.k         - Thermal conductivity
%   Node.rho       - Density (mass)
%   Node.C         - Heat capacity
%   Test.C         - Capacity calculated by an alternative formula
%   M1             - System matrix of the ODE discretization
%
%%% End of Section 0
%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [Node, Test, M1] = MeshGeneration(dx, dz, Nx, Nz, MaterialOption, Epsilon)

%******************************************************************
% Pre-allocation
%******************************************************************

N           = Nx*Nz;
Node.D      = zeros(N,1);
Node.C      = zeros(N,1);
Node.c      = zeros(N,1);
Node.R      = zeros(N,1);
Node.k      = zeros(N,1);
Node.rho    = zeros(N,1);
Node.coords = zeros(N,2);
Test.C      = zeros(N, 1);
M1          = zeros(N, N);

%******************************************************************
% Divide the Space & Define the Coordinates
%******************************************************************

for j=1:1:Nz
    for i=1:1:Nx
        Node.coords (i + (j - 1)*Nx, 1) = (i - 1)*dx;
        Node.coords (i + (j - 1)*Nx, 2) = (j - 1)*dz;
    end
end

%******************************************************************
% Set the Properties
%******************************************************************

switch MaterialOption

    case 1

        %========================================================
        % Constant Properties
        %========================================================

        k   = 1;     % Thermal conductivity
        rho = 1;     % Density (mass)
        c   = 1;     % Specific heat

        for i=1:1:N
            Node.k(i)   = k;
            Node.rho(i) = rho;
            Node.c(i)   = c;
        end

        % ----------------------------------------------------
        % Compute Derived Properties
        % ----------------------------------------------------

        for i=1:1:N
            Node.R(i) = dx/( dz*Node.k(i) );
            Node.D(i) = (Node.k(i))/(Node.c(i)*Node.rho(i));
            Node.C(i) = Node.c(i)*Node.rho(i)*dx*dz;
            Test.C(i) = (dx*dx)/((Node.D(i))*Node.R(i));
        end

    case 2
        % The Property has not been defined yet

end

%******************************************************************
% Modify the Capacity of Border and Corner Nodes
%******************************************************************

%%% The nodes are treated as centers of control volumes.
% Interior nodes correspond to full control volumes.
% Corner nodes correspond to one-quarter control volumes and thus carry
% 1/4 of the interior node capacity.
% Boundary nodes (excluding corners) correspond to half control volumes
% and therefore carry 1/2 of the interior node capacity.


for i=1:N
    rx=rem(i,Nx);

    if (i<Nx && i>1)                          % Upper Borders without corners
        Node.C(i) = (1/2)*Node.C(i);
        Test.C(i) = (1/2)*Test.C(i);
    end
    if (i>((Nx*(Nz-1))+1) && i< Nx*Nz)        % Lower Borders without corners
        Node.C(i) = (1/2)*Node.C(i);
        Test.C(i) = (1/2)*Test.C(i);
    end
    if ((rx ==1) && (i >1) && (i<Nx*(Nz-1)))  % Left Borders without corners
        Node.C(i) = (1/2)*Node.C(i);
        Test.C(i) = (1/2)*Test.C(i);
    end
    if ((rx==0)&& (i~=Nx) &&(i~=Nx*Nz))       % Right Borders without corners
        Node.C(i) = (1/2)*Node.C(i);
        Test.C(i) = (1/2)*Test.C(i);
    end
    if ((i==1)||(i == Nx) ||(i==((Nx*(Nz-1))+1))||(i == Nx*Nz) ) % The corners
        Node.C(i) = (1/4)*Node.C(i);
        Test.C(i) = (1/4)*Test.C(i);
    end

    if exist("Epsilon", 'var')
        % artificially modifying (heat)-capacity of a column to increas
        % stiffness:
        if mod(i-1,Nx)+1 == floor(Nx/3) % very hoping this expression is OK
                                        % (can't fully understand the meaning
                                        % of rx). Daniel
            Node.C(i) = Epsilon * Node.C(i);
            Test.C(i) = Epsilon * Test.C(i);
        end
    end
end

%******************************************************************
% Construct the Matrix M1 of the ODE System
%******************************************************************

for i=1:N
    rx=rem(i,Nx);

    if (rx>1 || rx<1)                                % left neighbor
        M1(i,i-1) = 1/Node.R(i-1)/Node.C(i);
        M1(i,i)   = -M1(i,i-1);
    end
    if (rx>0)                                        % right neighbor
        M1(i,i+1) = 1/Node.R(i)/Node.C(i);
        M1(i,i)   = M1(i,i) - M1(i,i+1);
    end
    if (i>Nx)                                         % Upper neighbor
        M1(i,i-Nx) = 1/Node.R(i-Nx)/Node.C(i);
        M1(i,i)    = M1(i,i) - M1(i,i-Nx);
    end
    if (i<=Nx*(Nz-1))                                 % Lower neighbor
        M1(i,i+Nx) = 1/Node.R(i)/Node.C(i);
        M1(i,i)    = M1(i,i) - M1(i,i+Nx);
    end
end

end

%%% End of Section 1
