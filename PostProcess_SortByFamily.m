%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 06.10.2025                                          %%%
% Contact : kendre01@gmail.com & mhmodsalh84@gmail.com          %%%
%******************************************************************
%%%                         Post-Process                         %%%
%******************************************************************

%% Section 1: Import Results Automatically
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
clc;
close all;

resultsFolder = fullfile(pwd, 'SavedResults');

if ~exist(resultsFolder, 'dir')
    error('The folder "SavedResults" does not exist.');
end

matFiles  = dir(fullfile(resultsFolder, '*.mat'));
fileNames = erase({matFiles.name}, '.mat');

excludedFiles = {'DataForNumericalMethods', 'myFile', 'Geometrydata'};
fileNames = setdiff(fileNames, excludedFiles, 'stable');

if isempty(fileNames)
    error('No result files were found in "SavedResults".');
end

%% Classify Detected Files
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

schemeFamilies = {'CNe', 'LNe2', 'LNe3', 'LNe4', 'CLQ', 'CLQ2', 'CLQ3', 'CLQ4', 'CpC', ...
    'OEHopscotch', 'LeapfrogHopscotch', 'ShiftedHopscotch', 'AsymShiftedHopscotch', ...
    'UPFD', 'Other'};

familyFiles.CNe                     = {};
familyFiles.LNe2                    = {};
familyFiles.LNe3                    = {};
familyFiles.LNe4                    = {};
familyFiles.CLQ                     = {};
familyFiles.CLQ2                    = {};
familyFiles.CLQ3                    = {};
familyFiles.CLQ4                    = {};
familyFiles.CpC                     = {};
familyFiles.OEHopscotch             = {};
familyFiles.LeapfrogHopscotch       = {};
familyFiles.ShiftedHopscotch        = {};
familyFiles.AsymShiftedHopscotch    = {};
familyFiles.UPFD                    = {};
familyFiles.Other                   = {};

for k = 1:numel(fileNames)

    fname = fileNames{k};
    family = DetectFamily(fname);

    familyFiles.(family){end+1} = fname;

end

disp(' ')
disp('📂 Detected result files grouped by scheme family:')
disp('--------------------------------------------------')

Family = {};
NumberOfFiles = [];
DetectedFiles = {};

for k = 1:numel(schemeFamilies)

    family = schemeFamilies{k};
    files  = familyFiles.(family);

    if isempty(files)
        continue;
    end

    Family{end+1,1}        = family;
    NumberOfFiles(end+1,1) = numel(files);
    DetectedFiles{end+1,1} = strjoin(files, ', ');

end

disp(table(Family, NumberOfFiles, DetectedFiles))

%% Load Data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

MaxError_all          = struct();
RelativeMaxError_all = struct();
RunTime_all           = struct();
dt_all                = struct();

MissingRelativeError = {};

for k = 1:numel(fileNames)

    fname = fileNames{k};
    data  = load(fullfile(resultsFolder, [fname '.mat']));

    if isfield(data, 'MaxError') && isfield(data, 'RunTime') && isfield(data, 'dt_values')

        MaxError_all.(fname) = data.MaxError;
        RunTime_all.(fname)  = data.RunTime;
        dt_all.(fname)       = data.dt_values;

        % ----------------------------------------------------
        % Relative maximum error
        % ----------------------------------------------------
        % Only use RelativeMaxError if it was explicitly saved
        % inside the result file.
        % ----------------------------------------------------

        if isfield(data, 'RelativeMaxError')

            RelativeMaxError_all.(fname) = data.RelativeMaxError;

        else

            fileFamily = DetectFamily(fname);

            MissingRelativeError{end+1,1} = fileFamily;
            MissingRelativeError{end,2}   = fname;

        end

    else
        warning('File "%s.mat" does not contain MaxError, RunTime, and dt_values. Skipped.', fname);
    end

end

%******************************************************************
% 📋 Display Files Missing RelativeMaxError
%******************************************************************

if ~isempty(MissingRelativeError)

    disp(' ')
    disp('⚠️ Files missing saved RelativeMaxError:')
    disp('----------------------------------------')

    MissingRelativeErrorTable = cell2table(MissingRelativeError, ...
        'VariableNames', {'SchemeFamily', 'FileName'});

    disp(MissingRelativeErrorTable)

else

    disp(' ')
    disp('✅ All detected result files contain saved RelativeMaxError.')

end

%% Section 2: Plot Style Definitions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

symbolSets.CNe  = {'o'};
symbolSets.LNe  = {'^', 'v', '>', '<'};
symbolSets.CLQ  = {'s', 'd'};
symbolSets.CLQ2 = {'p', 'h'};
symbolSets.CLQ3 = {'x', '+', '|', '_'};

defaultMarkers = {'*'};

colorSets.CNe = {
    [0.0000 0.4470 0.7410], ...
    [0.3010 0.7450 0.9330], ...
    [0.0000 0.2000 0.7000], ...
    [0.2000 0.6000 1.0000]
};

colorSets.LNe = {
    [0.4660 0.6740 0.1880], ...
    [0.0000 0.6000 0.3000], ...
    [0.6500 0.9500 0.0000], ...
    [0.0000 0.9000 0.4000]
};

colorSets.CLQ = {
    [0.8500 0.3250 0.0980], ...
    [0.9290 0.6940 0.1250], ...
    [0.6350 0.0780 0.1840], ...
    [1.0000 0.5000 0.0000]
};

colorSets.CLQ2 = {
    [0.4940 0.1840 0.5560], ...
    [0.7000 0.3000 0.9000], ...
    [0.5000 0.0000 0.5000], ...
    [0.8000 0.4000 1.0000]
};

colorSets.CLQ3 = {
    [1.0000 0.0000 0.0000], ...
    [1.0000 0.0000 1.0000], ...
    [0.8000 0.0000 0.2000], ...
    [0.6000 0.0000 0.0000]
};

defaultColors = {
    [0.0000 0.0000 0.0000], ...
    [0.4000 0.4000 0.4000]
};

lineStyleList = {'-', '--', ':', '-.'};

%% Section 3: Absolute Error — All Methods
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

PlotAllMethods(fileNames, MaxError_all, dt_all, ...
    symbolSets, colorSets, defaultMarkers, defaultColors, lineStyleList, ...
    'Maximum Error ||U - U_{ref}||_\infty', ...
    'Absolute Error vs. Time Step Size for All Methods', 1);

%% Section 4: Absolute Error — Each Family
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figureCounter = 2;

for f = 1:numel(schemeFamilies)

    family = schemeFamilies{f};

    if isempty(familyFiles.(family))
        continue;
    end

    PlotFamilyMethods(family, familyFiles.(family), MaxError_all, dt_all, ...
        symbolSets, colorSets, defaultMarkers, defaultColors, lineStyleList, ...
        'Maximum Error ||U - U_{ref}||_\infty', ...
        ['Absolute Error vs. Time Step Size — ' family ' Family'], ...
        figureCounter);

    figureCounter = figureCounter + 1;

end

%% Section 5: Relative Error — All Methods
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

PlotAllMethods(fileNames, RelativeMaxError_all, dt_all, ...
    symbolSets, colorSets, defaultMarkers, defaultColors, lineStyleList, ...
    'Relative Maximum Error', ...
    'Relative Error vs. Time Step Size for All Methods', ...
    figureCounter);

figureCounter = figureCounter + 1;

%% Section 6: Relative Error — Each Family
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for f = 1:numel(schemeFamilies)

    family = schemeFamilies{f};

    if isempty(familyFiles.(family))
        continue;
    end

    PlotFamilyMethods(family, familyFiles.(family), RelativeMaxError_all, dt_all, ...
        symbolSets, colorSets, defaultMarkers, defaultColors, lineStyleList, ...
        'Relative Maximum Error', ...
        ['Relative Error vs. Time Step Size — ' family ' Family'], ...
        figureCounter);

    figureCounter = figureCounter + 1;

end

%% Local Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function PlotAllMethods(fileNames, ErrorStruct, dt_all, ...
    symbolSets, colorSets, defaultMarkers, defaultColors, lineStyleList, ...
    yLabelText, titleText, figNumber)

figure(figNumber);
clf;
hold on;

categoryCounter.CNe                     = 0;
categoryCounter.LNe2                    = 0;
categoryCounter.LNe3                    = 0;
categoryCounter.LNe4                    = 0;
categoryCounter.CLQ                     = 0;
categoryCounter.CLQ2                    = 0;
categoryCounter.CLQ3                    = 0;
categoryCounter.CLQ4                    = 0;
categoryCounter.CpC                     = 0;
categoryCounter.OEHopscotch             = 0;
categoryCounter.LeapfrogHopscotch       = 0;
categoryCounter.ShiftedHopscotch        = 0;
categoryCounter.AsymShiftedHopscotch    = 0;
categoryCounter.UPFD                    = 0;
categoryCounter.Other                   = 0;

plottedMethods = 0;

for k = 1:numel(fileNames)

    fname = fileNames{k};

    if ~isfield(ErrorStruct, fname) || ~isfield(dt_all, fname)
        continue;
    end

    x = dt_all.(fname);
    y = ErrorStruct.(fname);

    if isempty(x) || isempty(y) || all(~isfinite(x)) || all(~isfinite(y))
        continue;
    end

    category = DetectFamily(fname);

    categoryCounter.(category) = categoryCounter.(category) + 1;
    idx = categoryCounter.(category);

    [marker, color, lineStyle] = GetPlotStyle(category, idx, ...
        symbolSets, colorSets, defaultMarkers, defaultColors, lineStyleList);

    plot(x, y, ...
        'LineStyle', lineStyle, ...
        'Marker', marker, ...
        'Color', color, ...
        'LineWidth', 1.8, ...
        'MarkerSize', 8, ...
        'DisplayName', fname);

    plottedMethods = plottedMethods + 1;

end

FormatFigure(yLabelText, titleText, plottedMethods);

hold off;

end

function PlotFamilyMethods(family, files, ErrorStruct, dt_all, ...
    symbolSets, colorSets, defaultMarkers, defaultColors, lineStyleList, ...
    yLabelText, titleText, figNumber)

figure(figNumber);
clf;
hold on;

plottedFamilyMethods = 0;

for k = 1:numel(files)

    fname = files{k};

    if ~isfield(ErrorStruct, fname) || ~isfield(dt_all, fname)
        continue;
    end

    x = dt_all.(fname);
    y = ErrorStruct.(fname);

    if isempty(x) || isempty(y) || all(~isfinite(x)) || all(~isfinite(y))
        continue;
    end

    [marker, color, lineStyle] = GetPlotStyle(family, k, ...
        symbolSets, colorSets, defaultMarkers, defaultColors, lineStyleList);

    plot(x, y, ...
        'LineStyle', lineStyle, ...
        'Marker', marker, ...
        'Color', color, ...
        'LineWidth', 1.8, ...
        'MarkerSize', 8, ...
        'DisplayName', fname);

    plottedFamilyMethods = plottedFamilyMethods + 1;

end

FormatFigure(yLabelText, titleText, plottedFamilyMethods);

hold off;

end

function family = DetectFamily(fname)

if startsWith(fname, 'CLQ4')
    family = 'CLQ4';
elseif startsWith(fname, 'CLQ3')
    family = 'CLQ3';
elseif startsWith(fname, 'CLQ2')
    family = 'CLQ2';
elseif startsWith(fname, 'CLQ')
    family = 'CLQ';
elseif startsWith(fname, 'LNe4')
    family = 'LNe4';
elseif startsWith(fname, 'LNe3')
    family = 'LNe3';
elseif startsWith(fname, 'LNe')
    family = 'LNe2';
elseif startsWith(fname, 'CNe')
    family = 'CNe';
elseif startsWith(fname, 'CpC')
    family = 'CpC';
elseif startsWith(fname, 'Hopscotch')
    family = 'OEHopscotch';
elseif startsWith(fname, 'LH')
    family = 'LeapfrogHopscotch';
elseif startsWith(fname, 'SH')
    family = 'ShiftedHopscotch';
elseif startsWith(fname, 'ASH')
    family = 'AsymShiftedHopscotch';
elseif startsWith(fname, 'UPFD')
    family = 'UPFD';
else
    family = 'Other';
end

end

function [marker, color, lineStyle] = GetPlotStyle(category, idx, ...
    symbolSets, colorSets, defaultMarkers, defaultColors, lineStyleList)

if isfield(symbolSets, category)
    markerList = symbolSets.(category);
else
    markerList = defaultMarkers;
end

if isfield(colorSets, category)
    colorListLocal = colorSets.(category);
else
    colorListLocal = defaultColors;
end

marker    = markerList{mod(idx-1, numel(markerList)) + 1};
color     = colorListLocal{mod(idx-1, numel(colorListLocal)) + 1};
lineStyle = lineStyleList{mod(idx-1, numel(lineStyleList)) + 1};

end

function FormatFigure(yLabelText, titleText, plottedMethods)

set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;

Ax = gca;
Ax.XAxis.FontSize = 16;
Ax.YAxis.FontSize = 16;
Ax.FontWeight     = 'bold';
Ax.TickLength     = [0.018 0.035];
Ax.LineWidth      = 1.2;

xlabel('Time Step Size \Deltat', ...
       'FontSize', 16, 'FontWeight', 'bold');

ylabel(yLabelText, ...
       'FontSize', 16, 'FontWeight', 'bold');

title(titleText, ...
      'FontWeight', 'bold', 'FontSize', 18);

if plottedMethods > 0
    legend('show', 'Location', 'best', ...
           'FontName', 'Times New Roman', ...
           'FontWeight', 'bold', ...
           'FontSize', 14, ...
           'FontAngle', 'italic');
else
    warning('No valid methods were plotted.');
end

end