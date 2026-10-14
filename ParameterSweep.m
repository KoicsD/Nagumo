addpath(pwd);
outputFolder = fullfile(pwd, 'SweepRuns');
if ~exist(outputFolder, "dir")
    mkdir(outputFolder);
end

BetaValues = [1 3.26 11.4 40 75 140 262];
DeltaValues = [0.17 1.2 8.5 60];
GammaValues = arrayfun(@(Delta) 0.5^Delta, DeltaValues);
aValues = [16 25 40 64 104];

[BB, DD, aa] = ndgrid(BetaValues, DeltaValues, aValues);
GG = arrayfun(@(Delta) 0.5^Delta, DD);
parameterTable = arrayfun( ...
    @(Beta, Delta, Gamma, a) struct( ...
        "Beta", Beta, ...
        "Delta", Delta, ...
        "Gamma", Gamma, ...
        "a", a, ...
        "workdir", fullfile( ...
            outputFolder, ...
            sprintf("Beta=%e_Delta=%e_Gammma=%e_a=%e", ...
                Beta, ...
                Delta, ...
                Gamma, ...
                a ...
            ) ...
        ) ...
    ), ...
    BB, DD, GG, aa ...
);


sz = size(parameterTable);
agE = struct;
% for paramconfig = reshape(parameterTable, [1 numel(parameterTable)])
% for paramconfig = parameterTable(:)'
for n = 1:numel(parameterTable)
    agE = assignAgE(agE, safeTestSystem(parameterTable(n)), n, sz);
end

save(fullfile(outputFolder, "SweapSummary.mat"), "parameterTable", "agE", '-mat');


function agE = safeTestSystem(paramconfig)
    origWorkdir = pwd;
    if ~exist(paramconfig.workdir, "dir")
        mkdir(paramconfig.workdir)
    end
    cleanupObj = onCleanup(@() cd(origWorkdir));
    cd(paramconfig.workdir)
    SystemSetUp
end

function agE = assignAgE(agE, currentAgE, n, tableSize)
    for name = convertCharsToStrings(fieldnames(currentAgE))'
        if ~isfield(agE, name)
            agE.(name).Abs = nan(tableSize);
            agE.(name).Rel = nan(tableSize);
        end
        agE.(name).Abs(n) = currentAgE.(name).Abs;
        agE.(name).Rel(n) = currentAgE.(name).Rel;
    end
end
