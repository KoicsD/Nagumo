function [BC, IC] = DefineConditions2(a)
% Initial value problem with initial function being below 0.4665
    if nargin < 1
        a = 40;
    end

    boundaryNames = {'Left', 'Right', 'Upper', 'Lower', 'Corners'};
    for boundary = boundaryNames
        BC.(boundary{1}).Type = 'Neumann';
        BC.(boundary{1}).Formula = @(t,x,z) 0;
    end

    % IC.Formula = @(x,z) +0.8334*sin(2*pi*(x+z+0.4))./(2*pi*(x+z+0.4))+0.25;
    IC.Formula = @(x,z) 0.5 ./ (1 + exp(a*(x+z-0.5)));

    %========================================================
    % Show selected boundary-condition types
    %========================================================
    
    fprintf('============================================================\n');
    fprintf('                    CONDITIONS DEFINED\n');
    fprintf('============================================================\n');
    fprintf('\n');
    
    for i = 1:length(boundaryNames)
    
        boundary = boundaryNames{i};
    
        fprintf('%-8s : %s\n', ...
            boundary, BC.(boundary).Type);
    
    end
    
    fprintf('\n');
    fprintf('Initial-condition formula successfully defined.\n');
    fprintf('\n');
    fprintf('Initial and boundary conditions completed successfully.\n');
    fprintf('============================================================\n');

end