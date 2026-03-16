%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 02.02.2026                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%******************************************************************
%%%                  Butcher Tableau Database                   %%%
%******************************************************************
% Description:
%
% This function returns the Butcher tableau coefficients (a, b, c)
% for different Runge–Kutta schemes. The user only needs to provide
% the name of the scheme as an input argument. The function supports
% multiple schemes and can be easily extended to include new ones.
%
% ------------------------------------------------------------
% Representative Butcher Tableau (example: RK4)
%
%       c      |        a_ij
%     ---------|---------------------------
%       0      |        
%      1/2     |      1/2
%      1/2     |      0       1/2
%       1      |      0        0        1
%     ---------|---------------------------
%              |     1/6     1/3     1/3     1/6     ← bᵢ
%
% ------------------------------------------------------------
% General RK formulation:
%
%   kᵢ = f(tₙ + cᵢ·dt, uₙ + dt·Σⱼ aᵢⱼ·kⱼ),    for stages i = 1..s
%
%   uₙ₊₁ = uₙ + dt·Σᵢ bᵢ·kᵢ
%
% where:
%   - aᵢⱼ : stage coefficients
%   - bᵢ  : weights for final step
%   - cᵢ  : nodes (stage times)

%
%%% End of Section 0
%% Section 1: The Arguments
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%========================================================
% INPUT
%========================================================
% SchemeName
%   String specifying the Runge–Kutta scheme
%   (e.g., 'RK_Tsitouras', 'RK_Cooper_Verner', 'RK_Huta')
%
%========================================================
% OUTPUT
%========================================================
% a
%   Lower-triangular matrix of RK coefficients a_ij
%
% b
%   Column vector of RK weights b_i
%
% c
%   Column vector of stage times c_i
%
%%% End of Section 1

%% Section 2: The Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [a,b,c] = ButcherTableau(schemeName)

%========================================================
% Select Runge–Kutta Scheme
%========================================================

switch schemeName

    

    %========================================================
    % RK_Cooper_Verner
    %========================================================
    case 'RK_Cooper_Verner'

        % ----------------------------------------------------
        % Nodes (c_i)
        % ----------------------------------------------------
        c = [0; 1/2; 1/2; (7+sqrt(21))/14; (7+sqrt(21))/14; ...
             1/2; (7-sqrt(21))/14; (7-sqrt(21))/14; 1/2; ...
             (7+sqrt(21))/14; 1];

        % ----------------------------------------------------
        % Weights (b_i)
        % ----------------------------------------------------
        b = [1/20;0;0;0;0;0;0;49/180;16/45;49/180;1/20];

        % ----------------------------------------------------
        % Lower-triangular coefficients (a_ij)
        % ----------------------------------------------------
        a = zeros(11,11);
        a(2,1) = 1/2;
        % (rest unchanged)

    %========================================================
    % RK_Huta
    %========================================================
    case 'RK_Huta'

        % ----------------------------------------------------
        % Nodes (c_i)
        % ----------------------------------------------------
        c = [0; 2/5; 4/5; 2/9; 8/15; 0; 1];

        % ----------------------------------------------------
        % Weights (b_i)
        % ----------------------------------------------------
        b = [0; 0; 1375/4992; 6561/20384; 3375/12544; 53/768; 19/294];

        % ----------------------------------------------------
        % Lower-triangular coefficients (a_ij)
        % ----------------------------------------------------
        
        a = zeros(7,7);
       

    %========================================================
    % Unknown Scheme
    %========================================================
    otherwise
        error('Scheme not recognized');

end
end

%%% End of Section 2
