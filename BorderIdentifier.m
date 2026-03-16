%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                         %%%
% Date    : 02.02.2026                                           %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com           %%%
%******************************************************************
%%%             2D Grid Boundary Identification                  %%%
%%%             for Structured Mesh Applications                 %%%
%******************************************************************
% DESCRIPTION:
%
% This function identifies and lists the border and corner nodes
% in a structured grid. The output includes:
%
%   - Corner nodes
%   - Left and right boundary nodes
%   - Upper and lower boundary nodes
%
% These lists are returned in the "Border" structure.
%
%******************************************************************
% INPUTS:
%   Nx : Number of grid points in x-direction
%   Nz : Number of grid points in z-direction
%
% OUTPUT:
%   Border.Corners : List of the 4 corner node indices
%   Border.Left    : List of left edge node indices (excluding corners)
%   Border.Right   : List of right edge node indices (excluding corners)
%   Border.Upper   : List of upper edge node indices (excluding corners)
%   Border.Lower   : List of lower edge node indices (excluding corners)
%
%%% End of Section 0

%% Section 1: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [Border] = BorderIdentifier(Nx, Nz)

%******************************************************************
% Pre-Allocation
%******************************************************************

%========================================================
% Allocate memory for border and corner node lists
%========================================================

N                  = Nx * Nz;
Border.Corners     = zeros(4, 1);
Border.Left        = zeros(Nz - 2, 1);
Border.Right       = zeros(Nz - 2, 1);
Border.Lower       = zeros(Nx - 2, 1);
Border.Upper       = zeros(Nx - 2, 1);

leftcounter   = 0;
rightcounter  = 0;
uppercounter  = 0;
lowercounter  = 0;
cornercounter = 0;

%******************************************************************
% Identify Borders and Corners
%******************************************************************

%========================================================
% Loop through each node to classify its location
%========================================================

for i = 1:N
    rx = rem(i, Nx);

    % ----------------------------------------------------
    % Upper border (excluding corners)
    % ----------------------------------------------------
    if (i < Nx && i > 1)
        uppercounter = uppercounter + 1;
        Border.Upper(uppercounter, 1) = i;
    end

    % ----------------------------------------------------
    % Lower border (excluding corners)
    % ----------------------------------------------------
    if (i > ((Nx * (Nz - 1)) + 1) && i < Nx * Nz)
        lowercounter = lowercounter + 1;
        Border.Lower(lowercounter, 1) = i;
    end

    % ----------------------------------------------------
    % Left border (excluding corners)
    % ----------------------------------------------------
    if ((rx == 1) && (i > 1) && (i < Nx * (Nz - 1)))
        leftcounter = leftcounter + 1;
        Border.Left(leftcounter, 1) = i;
    end

    % ----------------------------------------------------
    % Right border (excluding corners)
    % ----------------------------------------------------
    if ((rx == 0) && (i ~= Nx) && (i ~= Nx * Nz))
        rightcounter = rightcounter + 1;
        Border.Right(rightcounter, 1) = i;
    end

    % ----------------------------------------------------
    % Corner nodes
    % ----------------------------------------------------
    if ((i == 1) || (i == Nx) || (i == (Nx * (Nz - 1) + 1)) || (i == Nx * Nz))
        cornercounter = cornercounter + 1;
        Border.Corners(cornercounter, 1) = i;
    end
end

%******************************************************************
%  Check
%******************************************************************

%========================================================
% Confirm total number of identified border/corner nodes
%========================================================

counter = cornercounter + leftcounter + rightcounter + uppercounter + lowercounter;

if ((2 * (Nx - 2) + 2 * (Nz - 2)) + 4 ~= counter)
    warndlg([ ...
        ' The lists of the border nodes and corner nodes' ...
        ' might be calculated incorrectly. ' ...
        'Please check "BorderIdentifier.m" function'], 'Important');
end

end
%%% End of Section 1
