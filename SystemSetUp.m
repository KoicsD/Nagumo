%%  Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Name   : Endre Kovács & Mahmoud Saleh                            %%%
% Date   : 27.01.2026                                              %%%
% E-mail : kendre01@gmail.com & mhmodsalh84@gmail.com              %%%
%-----------------------------------------------------------------
% Affiliation:                                                     %%%
%   Endre Kovács — University of Miskolc,                          %%%
%                  Institute of Physics and Electrical Engineering %%%
%                                                                  %%%
%   Mahmoud Saleh — Technical University of Munich (TUM),          %%%
%                     TUM School of Life Sciences,                 %%%
%                     BioPAT and Digitalization Group              %%%
%******************************************************************
%%%              Nagumo-Type Diffusion Equation                    %%%
%%%                 in two Dimensions                              %%%
%******************************************************************
% DESCRIPTION:
% This script implements the 2D Nagumo-type diffusion equation,
% as studied in our published work [Reference: xxxxxxxx, 2026].
%
% Objectives:
%   1. Calculate a high-precision reference solution using MATLAB ode15s.
%
%   2. Solve the equation numerically using different schemes for comparison.
%
% Note:
% Variable names and notation may differ slightly from the reference,
% but all are clearly defined and documented within this code.
%
% 💡 For further insight into the numerical method and derivations,
%     please refer to the cited literature in Section 999 (References)
%     at the end of the script.

%******************************************************************

if numel(dbstack) <= 1
    clc;
    clear;
end
close all;

% Close any existing warning dialogs from previous runs
delete(findall(0, 'Type', 'figure'));

%%%% End of Section 0
%% Section 1: Domain Definition and Parameter Initialization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 🧊 Spatial Domain and Time Interval
%******************************************************************

%========================================================
% Domain Geometry and Grid Resolution
%========================================================

Lx = 1;                  % Length of the domain in x-direction
Lz = 1;                  % Length of the domain in z-direction
Nx = 101;                % Number of grid points along x
Nz = 101;                % Number of grid points along z
N  = Nx * Nz;            % Total number of grid points (nodes)
dx = Lx / (Nx - 1);      % Spatial step size in x-direction
dz = Lz / (Nz - 1);      % Spatial step size in z-direction

%========================================================
% Time Interval Definition
%========================================================

t0   = 0;                % Initial simulation time
tfin = 0.03;              % Final simulation time
Mh   = 21;               % Number of time-step refinements (for loop control)

%========================================================
% Coefficients in Nagumo Equation
%========================================================

Beta = 140;
Delta = 1.2;
Gamma = 0.5 ^Delta;

%========================================================
% Possible parameters of initial function
%========================================================

a = 20;

%========================================================
% Compatibility for ParamSweep:
%========================================================

if exist("paramconfig","var")
    Beta = paramconfig.Beta;
    Gamma = paramconfig.Gamma;
    Delta = paramconfig.Delta;
    a = paramconfig.a;
end

%========================================================
% Reference Solution Precision
%========================================================
%
% Precision defines the relative and absolute tolerances used by
% ode15s when calculating the reference solution.

Precision = 1e-12;

%******************************************************************
% 🧱 Material Property Selection
%******************************************************************

%========================================================
% Material Option
%========================================================
%
% You can choose between different material types by changing the
% value of "MaterialOption" below. Each option uses different
% values for diffusivity and other properties, defined in the
% MeshGeneration function.
%
% 👉 MaterialOption = 1 is the default and matches the settings
%     used to compute the reference .
%
% ⚠️ Changing this value will modify the material properties,
%     and the reference solution may no longer be valid.

MaterialOption = 1;
% MaterialOption = 2;



%%%% End of Section 1
%% Section 2: Create the Mesh, Set the Initial Conditions, & Identify the Border
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% Call MeshGeneration Function
%******************************************************************

%========================================================
% Mesh and Material Initialization
%========================================================
%
% This function creates the 2D spatial grid (mesh) and assigns the
% material properties for each node.
%
% Outputs:
%   Node : structure variable that contains the grid node coordinates and
%            their associated physical properties
%            (e.g. capacity, diffusivity, etc.)
%
%   Test : structure variable used later to verify the material property
%            calculations (see Section 4).
%
%   M1   : system matrix resulting from discretizing Nagumo Equation

[Node, Test, M1] = MeshGeneration(dx, dz, Nx, Nz, MaterialOption);
disp('✅ Mesh generated successfully.')

%******************************************************************
% CALL BorderIdentifier Function
%******************************************************************

%========================================================
% Identify Boundary Nodes
%========================================================
%
% BorderIdentifier detects which nodes lie on the boundary of the domain.
%
% Output:
%  Border : structure variable contains a list of boundary node indices

[Border] = BorderIdentifier(Nx, Nz);
disp('✅ Border nodes identified.')




%******************************************************************
% CALL DefineConditions Function
%******************************************************************

[BC, IC] = DefineConditions(a);  % hard-coded function
% [BC, IC] = UIDefineConditions();  % user-input

disp('✅ Initial and Boundary conditions defined.');


%========================================================
% Check Initial-Boundary Condition Compatibility
%========================================================

Compatibility = CheckConditionCompatibility( ...
    BC, IC, Border, Node, t0);

EvaluateConditionCompatibility(Compatibility);


%========================================================
% Set Initial Condition
%========================================================
%
% InitializeConditions sets the starting state of the system (U at t0).
%
% Output:
%   U0 : vector of initial values at each node (e.g. temperature or concentration)

U0 = InitializeConditions(Node, IC);
disp('✅ Initial conditions set.')


%%%% End of Section 2
%% Section 3: Benchmark Solution
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% CALL ReferenceSolutionode15s Function
%******************************************************************

%========================================================
% High-Precision Reference Solution
%========================================================
%
% This function computes a high-precision reference solution of the
% spatially discretized Nagumo equation using MATLAB ode15s.
%
% The treatment of the boundary conditions is determined from the
% BC structure.
%
% Output:
%   BenchMarkSolution : reference solution vector at t = tfin

BenchMarkSolution = ReferenceSolutionode15s( ...
    t0, tfin, U0, M1, Node, Border, BC, Beta, Gamma, Delta, Precision);

disp('✅ Reference solution computed.')

%******************************************************************
% CALL StiffnessCalculator Function
%******************************************************************

%========================================================
% Stiffness Analysis
%========================================================
%
% This function analyzes the system matrix (M1) to determine:
%
%  StiffRatio : The stiffness ratio of the ODE system
%   dtMAX     : Maximum stable time step for the explicit Euler method

[StiffRatio, dtMAX] = StiffnessCalculator(M1, N);
disp('✅ Stiffness ratio & maximum time-step successfully calculated.')

%%%% End of Section 3
%% Section 4: Test the Calculations
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% Compare Node and Test Structures
%******************************************************************

%========================================================
% Capacity Consistency Check
%========================================================
%
% This test checks whether the material capacity values (Node.C)
% match the expected values from the Test structure.
% If there's a mismatch, a warning dialog is shown.

check_1 = Test.C - Node.C;

if any(check_1 ~= 0)
    warndlg(['Capacity or material property calculations may be invalid. ' ...
        'Please check MeshGeneration.'], 'Important');
end

%******************************************************************
% ⚖ Check Physical Consistency of M1
%******************************************************************

%========================================================
% Conservation (Row-Sum) Check
%========================================================
%
% This check verifies that M1 is constructed correctly.
% Each row of M1 should sum to zero (within numerical accuracy).

rowSums   = sum(M1, 2);    % Sum Over the Rows of M1
tolerance = 1e-16;

nonZeroRows = find(abs(rowSums) > tolerance);

if isempty(nonZeroRows)
    fprintf('✅ M1 is physically consistent: all rows sum to zero.\n');
else
    fprintf('❌ M1 is NOT physically consistent!\n');
    fprintf('⚠️  %d rows do NOT sum to zero.\n', numel(nonZeroRows));

    % ----------------------------------------------------
    % Write inconsistent rows to file
    % ----------------------------------------------------

    rowIDs  = nonZeroRows(:);
    rowVals = rowSums(nonZeroRows);
    filename = 'InconsistentRows.dat';

    fid = fopen(filename, 'w');
    fprintf(fid, '%-8s, %-28s\n', 'RowID', 'RowSum');
    fprintf(fid, '%-8s, %-28s\n', '--------', '----------------------------');

    for i = 1:numel(rowIDs)
        fprintf(fid, '%-8d %-+28.16e\n', rowIDs(i), rowVals(i));
    end

    fclose(fid);

    fprintf('📄 File "%s" created with wide, aligned columns.\n', filename);

    hWarn = warndlg( ...
        ['Some rows in matrix M1 violate conservation laws.', newline, ...
        'See file "' filename '" for details.'], ...
        '⚠️ Matrix Consistency Warning');

    set(hWarn, 'Tag', 'M1ConsistencyWarning');
end

%%%% End of Section 4
%% Section 5: Save Data for Post-Processing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 💾 Create output folder if it does not exist
%******************************************************************
outputFolder = fullfile(pwd, 'SavedResults');

if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

%******************************************************************
% 💾 Save all relevant variables to a .mat file for use in numerical solvers
%******************************************************************

save(fullfile(outputFolder, 'DataForNumericalMethods.mat'),  ...
    'Lx', 'Lz', 'Nx', 'Nz', 'N', 'Node', 'Border', 'BC', 'IC', ...
    't0', 'tfin', 'Mh', 'Precision', 'Beta', 'Gamma', 'Delta', ...
    'U0', 'M1', 'StiffRatio', 'dtMAX', 'BenchMarkSolution')

%******************************************************************
% 💽 Save M1 separately using v7.3 format (useful for large matrices)
%******************************************************************

save(fullfile(outputFolder, 'myFile.mat'), 'M1', '-v7.3')

%%%% End of Section 5
%% Section 6: Initial Post-Processing and Visualization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 🖼️ Initial Post-Processing
%******************************************************************
%
% This section performs basic post-processing by visualizing:
%   1) The initial condition u(x, y, 0)
%   2) The analytical (reference) solution at the final time t = tfin

%========================================================
% Reshape Solution Vectors
%========================================================

X = reshape(Node.coords(:,1), Nx, Nz);
Y = reshape(Node.coords(:,2), Nx, Nz);
U0_matrix = reshape(U0, Nx, Nz);

%========================================================
% Plot Initial Condition
%========================================================

figure('Name', 'Initial Condition u(x,y,0)', 'Color', 'w');
PlotMathFunction(U0, Node, Nx, Nz)
title('Initial Condition u(x, y, 0)', 'FontWeight', 'bold');
axis([0 Lx 0 Lz 0 1]);
view(-45, 30);

%========================================================
% Plot Reference Solution at Final Time
%========================================================

figure('Name', 'Reference Solution u(x,y,t_{fin})', 'Color', 'w');
PlotMathFunction(BenchMarkSolution, Node, Nx, Nz)
title('Reference Solution at Final Time t_{fin}', 'FontWeight', 'bold');
axis([0 Lx 0 Lz 0 1]);
view(-45, 30);

%%%% End of Section 6
%% Section 7: Run Numerical Solver Scripts
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% ▶️ Run Numerical Time-Integration Schemes
%******************************************************************
%
% This section runs all available numerical solver scripts automatically.
%
% The scripts are grouped according to their scheme family:
%
%   - CNe   : Constant Neighbour schemes
%   - LNe   : Linear Neighbour schemes
%   - CLQ   : Constant-Linear-Quadratic schemes
%   - CLQ2  : CLQ schemes with two quadratic stages
%   - CLQ3  : CLQ schemes with three quadratic stages
%
% Each script saves its results automatically inside the SavedResults folder.

%******************************************************************
% 📋 List of Solver Scripts
%******************************************************************

solverScripts = { ...
    'CNeNew', 'CNeNewStrang', ...
    'CpCNew', 'CpCNewStrang', ...
    'LNe2New', 'LNe2NewStrang', ...
    'LNe3New', 'LNe3NewStrang', ...
    'LNe4New', 'LNe4NewStrang', ...
    'CLQNew', 'CLQNewStrang', ...
    'CLQ2New', 'CLQ2NewStrang', ...
    'CLQ3New', 'CLQ3NewStrang', ...
    'CLQ4New', 'CLQ4NewStrang', ...
    'HopscotchCNeNew', 'HopscotchCNeNewStrang', ...
    'LHCNeNew', 'LHCNeNewStrang'...
    'SHCNeNew', 'SHCNeNewStrang', ...
    'ASHCNeNew', 'ASHCNeNewStrang', ...
    'UPFDNew', 'UPFDNewStrang'
};

%******************************************************************
% ▶️ Execute Solver Scripts
%******************************************************************

agE = struct;  % to collect aggregated error values

for k = 1:numel(solverScripts)

    scriptNameToRun = solverScripts{k};
    %scriptPath = fullfile(pwd, [scriptNameToRun '.m']); % maybe simpler not to bother about path

    if exist([scriptNameToRun '.m'], 'file')

        try
            fprintf('\n▶️ Running: %s\n', scriptNameToRun);
            agE.(scriptNameToRun) = safeRunScript(scriptNameToRun);  % let's nest invocation to an inner scope and collect aggr. err. value
            fprintf('✅ Finished: %s\n', scriptNameToRun);
        catch ME
            warning("Error while running %s.m: %s", scriptNameToRun, ME.getReport())
        end

    else

        warning('Solver script "%s.m" was not found and will be skipped.', scriptNameToRun);
        
        % TODO: Consider making possible to move on to next algorithm not
        % only if script is not found but also on other types of error
        % (using try-catch syntax)

    end

end

%%%% End of Section 7
%% Section 999: References
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%******************************************************************
% 📚 References
%******************************************************************
%
% [1] Endre Kovács, János Majár, Mahmoud Saleh,
%     “Unconditionally Positive, Explicit, Fourth Order Method for the 
%     Diffusion- and Nagumo-Type Diffusion–Reaction Equations,” 
%     *Applied Numerical Mathematics*, 2024.
%
% [2] Endre Kovács, András Gilicz, 
%     "New Stable Method to Solve Heat Conduction Problems in Extremely Large Systems", 
%     Design of Machines and Structures, Vol. 8, No. 2, pp. 30–38, 2018.
%
% [3] Endre Kovács,
%     “A class of new stable, explicit methods to solve the non-stationary heat equation,”
%     Numerical Methods for Partial Differential Equations, vol. 37, no. 3, pp. 2469–2489, 2021.
%     https://doi.org/10.1002/num.22730

%%%% End of Section 999


function [agE] = safeRunScript(scriptName)  % need to avoid clearing variables of SystemSetup.m by 'clear' in invoked script
    run(scriptName)  % maybe simpler not to bother about paths
    agE = struct( ...
        'Abs', sum(log10(MaxError)), ...
        'Rel', sum(log10(RelativeMaxError)) ...
    );
    save(fullfile(outputFolder, [scriptName '.mat']), "agE", '-append')
end