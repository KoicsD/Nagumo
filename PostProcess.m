%% Section 0: General Information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Authors : Endre Kovács & Mahmoud Saleh                        %%%
% Date    : 18.08.2026                                          %%%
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
timeMeas = true;

if ~exist(resultsFolder, 'dir')
    error('The folder "SavedResults" does not exist.');
end

matFiles = dir(fullfile(resultsFolder, '*.mat'));
fileNames = erase({matFiles.name}, '.mat');

excludedFiles = {'DataForNumericalMethods', 'myFile', 'Geometrydata'};
fileNames = setdiff(fileNames, excludedFiles, 'stable');

if isempty(fileNames)
    error('No result files were found in "SavedResults".');
end

%% Classify Detected Files by Nonlinear Treatment
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nonLinTreatments = {'Old', 'OldStrang', 'New', 'NewStrang', 'Other'};

treatmentFiles.Old = {};
treatmentFiles.OldStrang = {};
treatmentFiles.New = {};
treatmentFiles.NewStrang = {};
treatmentFiles.Other = {};

for k = 1:numel(fileNames)
    fname = fileNames{k};
    treatment = DetectTreatment(fname);

    treatmentFiles.(treatment){end + 1} = fname;
end

disp(' ')
disp('📂 Detected result files grouped by nonlinear treatment:')
disp('---------------------------------------------------------')

Treatment = {};
NumberOfFiles = [];
DetectedFiles = {};

for k = 1:numel(nonLinTreatments)
    treatment = nonLinTreatments{k};
    files = treatmentFiles.(treatment);

    if isempty(files)
        continue;
    end

    Treatment{end + 1, 1} = treatment;
    NumberOfFiles(end + 1, 1) = numel(files);
    DetectedFiles{end + 1, 1} = strjoin(files, ', ');
end

disp(table(Treatment, NumberOfFiles, DetectedFiles))

%% Load Data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

MaxError_all = struct();
RelativeMaxError_all = struct();
RunTime_all = struct();
dt_all = struct();

MissingRelativeError = {};

for k = 1:numel(fileNames)
    fname = fileNames{k};
    data = load(fullfile(resultsFolder, [fname '.mat']));

    if isfield(data, 'MaxError') && ...
            isfield(data, 'RunTime') && ...
            isfield(data, 'dt_values')

        MaxError_all.(fname) = data.MaxError;
        RunTime_all.(fname) = data.RunTime;
        dt_all.(fname) = data.dt_values;

        if isfield(data, 'RelativeMaxError')
            RelativeMaxError_all.(fname) = data.RelativeMaxError;
        else
            MissingRelativeError{end + 1, 1} = DetectTreatment(fname);
            MissingRelativeError{end, 2} = fname;
        end
    else
        warning(['File "%s.mat" does not contain MaxError, RunTime, ' ...
                 'and dt_values. Skipped.'], fname);
    end
end

if ~isempty(MissingRelativeError)
    disp(' ')
    disp('⚠️ Files missing saved RelativeMaxError:')
    disp('----------------------------------------')

    MissingRelativeErrorTable = cell2table( ...
        MissingRelativeError, ...
        'VariableNames', {'NonlinearTreatment', 'FileName'});

    disp(MissingRelativeErrorTable)
else
    disp(' ')
    disp('✅ All detected result files contain saved RelativeMaxError.')
end

%% Section 2: Plot Style Definitions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

symbolSet = { ...
    'o', 'x', '+', '*', '^', 'v', ...
    '<', '>', 's', 'd', 'p', 'h'};

lineStyleSet = {'-', '--', ':', '-.'};

diffusionFamilies = { ...
    'CNe', ...
    'LNe2', ...
    'LNe3', ...
    'LNe4', ...
    'CLQ', ...
    'CLQ2', ...
    'CLQ3', ...
    'CLQ4', ...
    'CpC', ...
    'OEHopscotch', ...
    'LeapfrogHopscotch', ...
    'ShiftedHopscotch', ...
    'AsymShiftedHopscotch', ...
    'UPFD', ...
    'Other'};

% The order corresponds to:
% Old, OldStrang, New, NewStrang.
lineWidthSet = [1.4, 1.9, 2.8, 2.3];

% Fixed palette: adding/removing result files does not change colors.
colorSet = [ ...
    0.0000, 0.1170, 0.8810; ...
    0.8500, 0.3250, 0.0980; ...
    0.9290, 0.6940, 0.1250; ...
    0.4940, 0.1840, 0.5560; ...
    0.4660, 0.6740, 0.1880; ...
    0.3010, 0.7450, 0.9330; ...
    0.6350, 0.0780, 0.1840; ...
    0.000, 0.000, 0.000; ...
    0.0000, 0.6000, 0.5000; ...
    0.6000, 0.6000, 0.6000; ...
    0.9900, 0.000, 0.9000; ...
    0.290, 0.940, 0.1250; ...
    0.0000, 0.06444, 0.09999; ...
    0.9400, 0.5540, 0.5560; ...
    ];

plotStyles = BuildPlotStyles( ...
    fileNames, ...
    nonLinTreatments, ...
    diffusionFamilies, ...
    symbolSet, ...
    colorSet, ...
    lineStyleSet, ...
    lineWidthSet);

DisplayStyleAssignments(fileNames, plotStyles);

%% Section 3: Absolute Error — All Methods
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

PlotMethods( ...
    fileNames, ...
    MaxError_all, ...
    ternary(timeMeas, RunTime_all, dt_all), ...
    plotStyles, ...
    ternary(timeMeas, 'Execution Time [s]', 'Time Step Size \Deltat'), ...
    'Maximum Error ||U - U_{ref}||_\infty', ...
    sprintf( ...
        'Absolute Error vs. %s for All Methods', ...
        ternary(timeMeas, 'Execution Time', 'Time Step Size')), ...
    1);

%% Section 4: Absolute Error — Each Nonlinear Treatment
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figureCounter = 2;

for k = 1:numel(nonLinTreatments)
    treatment = nonLinTreatments{k};
    files = treatmentFiles.(treatment);

    if isempty(files)
        continue;
    end

    PlotMethods( ...
        files, ...
        MaxError_all, ...
        ternary(timeMeas, RunTime_all, dt_all), ...
        plotStyles, ...
        ternary(timeMeas, 'Execution Time [s]', 'Time Step Size \Deltat'), ...
        'Maximum Error ||U - U_{ref}||_\infty', ...
        sprintf( ...
            'Absolute Error vs. %s —  %s Treatment', ...
            ternary(timeMeas, 'Execution Time', 'Time Step Size'), ...
            treatment), ...
        figureCounter);

    figureCounter = figureCounter + 1;
end

%% Section 5: Relative Error — All Methods
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

PlotMethods( ...
    fileNames, ...
    RelativeMaxError_all, ...
    ternary(timeMeas, RunTime_all, dt_all), ...
    plotStyles, ...
    ternary(timeMeas, 'Execution Time [s]', 'Time Step Size \Deltat'), ...
    'Relative Maximum Error', ...
    sprintf( ...
        'Relative Error vs. %s for All Methods', ...
        ternary(timeMeas, 'Execution Time', 'Time Step Size')), ...
    figureCounter);

figureCounter = figureCounter + 1;

%% Section 6: Relative Error — Each Nonlinear Treatment
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for k = 1:numel(nonLinTreatments)
    treatment = nonLinTreatments{k};
    files = treatmentFiles.(treatment);

    if isempty(files)
        continue;
    end

    PlotMethods( ...
        files, ...
        RelativeMaxError_all, ...
        ternary(timeMeas, RunTime_all, dt_all), ...
        plotStyles, ...
        ternary(timeMeas, 'Execution Time [s]', 'Time Step Size \Deltat'), ...
        'Relative Maximum Error', ...
        sprintf( ...
            'Relative Error vs. %s —  %s Treatment', ...
            ternary(timeMeas, 'Execution Time', 'Time Step Size'), ...
            treatment), ...
        figureCounter);

    figureCounter = figureCounter + 1;
end

%% Local Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function plotStyles = BuildPlotStyles( ...
    fileNames, ...
    nonLinTreatments, ...
    diffusionFamilies, ...
    symbolSet, ...
    colorSet, ...
    lineStyleSet, ...
    lineWidthSet)

plotStyles = struct();

for k = 1:numel(fileNames)
    fname = fileNames{k};

    treatment = DetectTreatment(fname);
    diffusionFamily = DetectFamily(fname);

    familyIndex = FindCategoryIndex( ...
        diffusionFamily, diffusionFamilies);

    treatmentIndex = FindCategoryIndex( ...
        treatment, nonLinTreatments);

    markerIndex = mod(familyIndex - 1, numel(symbolSet)) + 1;
    colorIndex = mod(familyIndex - 1, size(colorSet, 1)) + 1;

    if treatmentIndex <= numel(lineStyleSet)
        lineStyleIndex = treatmentIndex;
    else
        lineStyleIndex = 1;
    end

    if treatmentIndex <= numel(lineWidthSet)
        lineWidth = lineWidthSet(treatmentIndex);
    else
        lineWidth = 1.6;
    end

    plotStyles.(fname).marker = symbolSet{markerIndex};
    plotStyles.(fname).color = colorSet(colorIndex, :);
    plotStyles.(fname).lineStyle = lineStyleSet{lineStyleIndex};
    plotStyles.(fname).lineWidth = lineWidth;
    plotStyles.(fname).treatment = treatment;
    plotStyles.(fname).diffusionFamily = diffusionFamily;
end

end

function index = FindCategoryIndex(category, categoryList)

index = find(strcmp(categoryList, category), 1);

if isempty(index)
    index = numel(categoryList);
end

end

function PlotMethods( ...
    files, ...
    ErrorStruct, ...
    TimeStruct, ...
    plotStyles, ...
    xLabelText, ...
    yLabelText, ...
    titleText, ...
    figNumber)

figure(figNumber);
clf;
hold on;

validFiles = GetValidFiles(files, ErrorStruct, TimeStruct, plotStyles);

if isempty(validFiles)
    FormatFigure(xLabelText, yLabelText, titleText, 0, gobjects(0), {});
    hold off;
    return;
end

plotOrder = GetPlotOrder(validFiles, plotStyles);

plotHandles = gobjects(numel(validFiles), 1);
handleFileNames = cell(numel(validFiles), 1);

plottedMethods = 0;

for k = 1:numel(plotOrder)
    fname = plotOrder{k};

    x = TimeStruct.(fname);
    y = ErrorStruct.(fname);
    style = plotStyles.(fname);

    plottedMethods = plottedMethods + 1;

    plotHandles(plottedMethods) = plot( ...
        x, ...
        y, ...
        'LineStyle', style.lineStyle, ...
        'Marker', style.marker, ...
        'Color', style.color, ...
        'LineWidth', style.lineWidth, ...
        'MarkerSize', 8, ...
        'DisplayName', fname);

    handleFileNames{plottedMethods} = fname;
end

[legendHandles, legendNames] = RestoreLegendOrder( ...
    validFiles, plotHandles, handleFileNames);

FormatFigure( ...
    xLabelText, ...
    yLabelText, ...
    titleText, ...
    plottedMethods, ...
    legendHandles, ...
    legendNames);

hold off;

end

function validFiles = GetValidFiles( ...
    files, ...
    ErrorStruct, ...
    dt_all, ...
    plotStyles)

validFiles = {};

for k = 1:numel(files)
    fname = files{k};

    if ~isfield(ErrorStruct, fname) || ...
            ~isfield(dt_all, fname) || ...
            ~isfield(plotStyles, fname)
        continue;
    end

    x = dt_all.(fname);
    y = ErrorStruct.(fname);

    if isempty(x) || ...
            isempty(y) || ...
            all(~isfinite(x)) || ...
            all(~isfinite(y))
        continue;
    end

    validFiles{end + 1} = fname;
end

end

function plotOrder = GetPlotOrder(files, plotStyles)

lineWidths = zeros(numel(files), 1);

for k = 1:numel(files)
    lineWidths(k) = plotStyles.(files{k}).lineWidth;
end

[~, order] = sort(lineWidths, 'descend');

plotOrder = files(order);

end

function [legendHandles, legendNames] = RestoreLegendOrder( ...
    originalFileOrder, ...
    plotHandles, ...
    handleFileNames)

legendHandles = gobjects(numel(originalFileOrder), 1);
legendNames = cell(numel(originalFileOrder), 1);

legendCount = 0;

for k = 1:numel(originalFileOrder)
    fname = originalFileOrder{k};

    handleIndex = find(strcmp(handleFileNames, fname), 1);

    if isempty(handleIndex)
        continue;
    end

    legendCount = legendCount + 1;
    legendHandles(legendCount) = plotHandles(handleIndex);
    legendNames{legendCount} = fname;
end

legendHandles = legendHandles(1:legendCount);
legendNames = legendNames(1:legendCount);

end

function treatment = DetectTreatment(fname)

if endsWith(fname, 'OldStrang')
    treatment = 'OldStrang';
elseif endsWith(fname, 'NewStrang')
    treatment = 'NewStrang';
elseif endsWith(fname, 'Old')
    treatment = 'Old';
elseif endsWith(fname, 'New')
    treatment = 'New';
else
    treatment = 'Other';
end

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

function DisplayStyleAssignments(fileNames, plotStyles)

Method = cell(numel(fileNames), 1);
DiffusionSolver = cell(numel(fileNames), 1);
NonlinearTreatment = cell(numel(fileNames), 1);
Marker = cell(numel(fileNames), 1);
LineStyle = cell(numel(fileNames), 1);
LineWidth = zeros(numel(fileNames), 1);
ColorRGB = cell(numel(fileNames), 1);

for k = 1:numel(fileNames)
    fname = fileNames{k};
    style = plotStyles.(fname);

    Method{k} = fname;
    DiffusionSolver{k} = style.diffusionFamily;
    NonlinearTreatment{k} = style.treatment;
    Marker{k} = style.marker;
    LineStyle{k} = style.lineStyle;
    LineWidth(k) = style.lineWidth;
    ColorRGB{k} = mat2str(style.color, 3);
end

disp(' ')
disp('🎨 Plot style assignments:')
disp('--------------------------')

disp(table( ...
    Method, ...
    DiffusionSolver, ...
    NonlinearTreatment, ...
    Marker, ...
    LineStyle, ...
    LineWidth, ...
    ColorRGB))

end

function FormatFigure( ...
    xLabelText, ...
    yLabelText, ...
    titleText, ...
    plottedMethods, ...
    legendHandles, ...
    legendNames)

set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;

Ax = gca;
Ax.XAxis.FontSize = 16;
Ax.YAxis.FontSize = 16;
Ax.FontWeight = 'bold';
Ax.TickLength = [0.018 0.035];
Ax.LineWidth = 1.2;

xlabel( ...
    ... 'Time Step Size \Deltat', ...
    xLabelText, ...
    'FontSize', 16, ...
    'FontWeight', 'bold');

ylabel( ...
    yLabelText, ...
    'FontSize', 16, ...
    'FontWeight', 'bold');

title( ...
    titleText, ...
    'FontWeight', 'bold', ...
    'FontSize', 18);

if plottedMethods > 0
    legend( ...
        legendHandles, ...
        legendNames, ...
        'Location', 'best', ...
        'FontName', 'Times New Roman', ...
        'FontWeight', 'bold', ...
        'FontSize', 14, ...
        'FontAngle', 'italic');
else
    warning('No valid methods were plotted.');
end

end

function chosen = ternary(varargin)
    chosen = varargin{end-varargin{1}}();
end