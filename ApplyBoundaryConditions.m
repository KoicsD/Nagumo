function U = ApplyBoundaryConditions(U, Border, Node, time, x0, Beta, Gamma, Delta)
% ApplyBoundaryConditions
% ---------------------------------------------------------------
% Updates Dirichlet boundary values for the Nagumo equation.
%
% Inputs:
%   U      : solution vector
%   Border : structure containing boundary node indices
%   Node   : structure containing nodal coordinates
%   time   : current simulation time
%   x0     : initial wave-front location
%   Beta   : model parameter beta
%   Gamma  : model parameter gamma
%   Delta  : model parameter delta
%
% Output:
%   U      : solution vector after boundary update
% ---------------------------------------------------------------

    Kappa = sqrt(4 * Beta * (1 + Delta));
    Sigma = (Kappa * Delta) / (4 * (1 + Delta));
    v     = ((1 + Delta - Gamma) * Kappa) / (2 * (1 + Delta));

    borderNodes = [Border.Left; Border.Right; Border.Lower; Border.Upper; Border.Corners];

    for k = 1:length(borderNodes)
        i   = borderNodes(k);
        x_i = Node.coords(i, 1);

        U(i) = (Gamma / 2 * (1 + tanh(Sigma * Gamma * ...
            (x_i - v * time - x0))))^(1 / Delta);
    end
end