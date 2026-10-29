outputFolder = "SweepRuns";
summaryFile = fullfile(outputFolder, "SweapSummary.mat");
S = load(summaryFile, "parameterTable");

parameterTable = S.parameterTable;
agE = struct();
sz = size(parameterTable);

for n = 1:numel(parameterTable)

    resultsFolder = fullfile(parameterTable(n).workdir, "SavedResults");

    matFiles = dir(fullfile(resultsFolder, "*.mat"));

    excludedFiles = ["DataForNumericalMethods", "myFile", "Geometrydata"];

    currentAgE = struct();

    for k = 1:numel(matFiles)

        [~, fname] = fileparts(matFiles(k).name);

        if ismember(string(fname), excludedFiles)
            continue
        end

        filePath = fullfile(resultsFolder, matFiles(k).name);

        if ~ismember("agE", string(who("-file", filePath)))
            continue
        end
    
        data = load(filePath, "agE");
        currentAgE.(fname) = data.agE;

    end

    agE = assignAgE(agE, currentAgE, n, sz);

    fprintf("Recovered case %d/%d\n", n, numel(parameterTable));
end

save(fullfile(outputFolder, "SweapSummary_recovered.mat"), ...
    "parameterTable", "agE", "-mat");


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