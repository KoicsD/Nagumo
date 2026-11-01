addpath(pwd);
outputFolder = fullfile(pwd, 'SweepRuns');
if ~exist(outputFolder, "dir")
    mkdir(outputFolder);
end

BetaValue = 140;
DeltaValue = 1.2;
GammaValue = 0.5^1.2;
aValues = [16 25 40 64 85];

parameterTable = arrayfun( ...
    @(a) struct( ...
        "Beta", BetaValue, ...
        "Delta", DeltaValue, ...
        "Gamma", GammaValue, ...
        "a", a, ...
        "workdir", fullfile( ...
            outputFolder, ...
            sprintf("Beta=%e_Delta=%e_Gammma=%e_a=%e", ...
                BetaValue, ...
                DeltaValue, ...
                GammaValue, ...
                a ...
            ) ...
        ) ...
    ), ...
    aValues ...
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
