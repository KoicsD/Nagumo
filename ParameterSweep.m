addpath(pwd);
outputFolder = fullfile(pwd, 'SweepRuns');
if ~exist(outputFolder, "dir")
    mkdir(outputFolder);
end

BetaValue = 40;
DeltaValues = [9.1136e-3 2.415e-2 0.064 0.17 0.45 1.2 3.2 8.5 23 60 160 425];
GammaValues = arrayfun(@(Delta) 0.5^Delta, DeltaValues);

parameterTable = arrayfun( ...
    @(Delta, Gamma) struct( ...
        "Beta", BetaValue, ...
        "Delta", Delta, ...
        "Gamma", Gamma, ...
        "workdir", fullfile( ...
            outputFolder, ...
            sprintf("Beta=%e_Delta=%e_Gammma=%e", ...
                BetaValue, ...
                Delta, ...
                Gamma ...
            ) ...
        ) ...
    ), ...
    DeltaValues, GammaValues...
);


sz = size(parameterTable);
N = prod(sz);
agE = struct;
% for paramconfig = reshape(parameterTable, [1 numel(parameterTable)])
% for paramconfig = parameterTable(:)'
for n = 1:N
    fprintf('SWEEP CASE %d/%d\n', n, N);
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
