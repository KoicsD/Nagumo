%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 06.10.2025                                          %%%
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
%%%                         Post-Process                         %%%
%******************************************************************
% DESCRIPTION:
%
% This script handles the **automated post-processing and visualization**
% of results from multiple explicit schemes used to solve the Nagumo Equation.
%
% Its core functionalities include:
%
%   🔹 Automatically importing all `.mat` result files in the current folder
%      (excluding setup or auxiliary files).
%
%   🔹 Extracting and organizing key metrics:
%         • MaxError    : Maximum absolute error ||U − U_ref||∞
%         • RunTime     : Total runtime per method
%         • dt_values   : Time step sizes used for refinement
%
%   🔹 Generating a log–log convergence plot:
%         • MaxError vs. Time Step Size Δt
%         • Each numerical method is plotted with a distinct color and label
%
% The script is **method-agnostic** and compatible with any solver output,
% provided the `.mat` file contains the expected variables:
%
%       → MaxError, RunTime, dt_values
%
%%% End of Section 0

%% Section 1: Import Results Automatically
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
clc;
close all;

%******************************************************************
% 🔍 Auto-Detect and Filter .mat Files
%******************************************************************

matFiles = dir('*.mat');                      % Detect all .mat files
fileNames = erase({matFiles.name}, '.mat');   % Strip extensions

% List of files to exclude from loading
excludedFiles = {'DataForNumericalMethods', 'myFile', 'Geometrydata'};
fileNames = setdiff(fileNames, excludedFiles, 'stable');

% Display detected result files
disp('📂 Detected result files (after exclusion):');
disp(fileNames);

%******************************************************************
% 🧮 Preallocate Storage Structures
%******************************************************************

MaxError_all = struct();
RunTime_all  = struct();
dt_all       = struct();

%******************************************************************
% 📥 Load Data from Each File
%******************************************************************

for k = 1:numel(fileNames)
    fname = fileNames{k};
    load(fname);  % Loads: MaxError, RunTime, dt_values
    
    MaxError_all.(fname) = MaxError;
    RunTime_all.(fname)  = RunTime;
    dt_all.(fname)       = dt_values;
end

%%% End of Section 1
%% Section 2: Plotting — Error vs. Time Step Size
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure(1); clf;

%******************************************************************
% 🎨 Define Custom Color Palette
%******************************************************************

magenta         = [1 0 1];
yellowgreen     = [0.65 0.95 0];
green           = [0 0.9 0.4];
light_greenblue = [0 0.8 0.9];
lightblue       = [0.5 0.8 1];
darkblue        = [0.1 0.1 0.7];
purple          = [0.5 0 0.5];
honey           = [0.9290 0.6940 0.1250];
blue            = [0 0 1];
blood           = [0.6350 0.0780 0.1840];
lightblood      = [0.8500 0.3250 0.0980];
mahmoud1        = [0.4940 0.1840 0.5560];
mahmoud2        = [0.3010 0.7450 1];
red             = [1 0 0];

colorList = {yellowgreen, green, light_greenblue, lightblue, darkblue, ...
             purple, red, honey, blood, lightblood, mahmoud1, mahmoud2, ...
             blue, magenta};

%******************************************************************
% 🔷 Define Method Families and Marker Symbols
%******************************************************************

% Constant-Neighbour-based methods (CNe, LNe, CLQ, CLQ2, ...)
familyMarkers.CLQn = 'o';

% Runge–Kutta-based methods (RK5, RK6, RK_Cooper_Verner, ...)
familyMarkers.RK = 's';

% Fallback marker for unclassified methods
defaultMarker = '*';

%******************************************************************
% 🔗 Define Line Style Pattern
%******************************************************************

lineStyleList = {'-', '--', ':', '-.'};

%******************************************************************
% 📊 Loop Over Methods and Plot Error vs. Time Step Size
%******************************************************************

for k = 1:numel(fileNames)

    fname = fileNames{k};

    %==============================================================
    % 🔍 Detect Method Family Based on File Name
    %==============================================================

    if startsWith(fname, {'CNe','LNe','CLQ'})
        family = 'CLQn';            % Constant-Neighbour family
    elseif startsWith(fname, 'RK')
        family = 'RK';            % Runge–Kutta family
    else
        family = 'Unknown';
    end

    %==============================================================
    % 🎨 Assign Color (unique per method)
    %==============================================================

    color = colorList{mod(k-1, numel(colorList)) + 1};

    %==============================================================
    % 🔷 Assign Marker (shared within family)
    %==============================================================

    if isfield(familyMarkers, family)
        marker = familyMarkers.(family);
    else
        marker = defaultMarker;
    end

    %==============================================================
    % 🔗 Assign Line Style (cycled)
    %==============================================================

    lineStyle = lineStyleList{mod(k-1, numel(lineStyleList)) + 1};

    %==============================================================
    % 📈 Plot
    %==============================================================

    plot(dt_all.(fname), MaxError_all.(fname), ...
        'LineStyle', lineStyle, ...
        'Marker', marker, ...
        'Color', color, ...
        'LineWidth', 1.8, ...
        'MarkerSize', 8, ...
        'DisplayName', fname);

    hold on;
end

%******************************************************************
% 🛠️ Customize Axes, Labels, and Legend
%******************************************************************

legend('show', 'Location', 'best', ...
       'FontName', 'Times New Roman', ...
       'FontWeight', 'bold', ...
       'FontSize', 16, ...
       'FontAngle', 'italic');

xlabel('Time Step Size \Deltat', ...
       'FontSize', 16, 'FontWeight', 'bold');

ylabel('Maximum Error ||U - U_{ref}||_\infty', ...
       'FontSize', 16, 'FontWeight', 'bold');

set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;

Ax = gca;
Ax.XAxis.FontSize = 16;
Ax.YAxis.FontSize = 16;
Ax.FontWeight     = 'bold';
Ax.TickLength     = [0.018 0.035];
Ax.LineWidth      = 1.2;

title('Error vs. Time Step Size for All Methods', ...
      'FontWeight', 'bold', 'FontSize', 18);

%%% End of Section 2
