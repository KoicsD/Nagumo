addpath(pwd);
outputFolder = fullfile(pwd, 'SweepRuns');
if ~exist(outputFolder, "dir")
    mkdir(outputFolder);
end

BetaValue = 140;
DeltaValue = 1.2;
GammaValue = 0.5^DeltaValue;
EpsilonValues = 10.^(-3:3);

parameterTable = arrayfun( ...
    @(Epsilon) struct( ...
        "Beta", BetaValue, ...
        "Delta", DeltaValue, ...
        "Gamma", GammaValue, ...
        "Epsilon", Epsilon, ...
        "workdir", fullfile( ...
            outputFolder, ...
            sprintf("Beta=%e_Delta=%e_Gammma=%e_Eps=%e", ...
                BetaValue, ...
                DeltaValue, ...
                GammaValue, ...
                Epsilon ...
            ) ...
        ) ...
    ), ...
    EpsilonValues...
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
