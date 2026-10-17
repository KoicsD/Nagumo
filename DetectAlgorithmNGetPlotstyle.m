function [solver, treatment, color, style, width, marker, solverID, treatmentID] = DetectAlgorithmNGetPlotstyle(algName)
    
    % initialize persistent structures
    persistent DIFFUSION_STRUCT TREATMENT_STRUCT
    if isempty(DIFFUSION_STRUCT) || isempty(TREATMENT_STRUCT)
        [DIFFUSION_STRUCT, TREATMENT_STRUCT] = buildStyleTable([
            "CNe"
            "CpC"
            "LNe2"
            "LNe3"
            "LNe4"
            "CLQ"
            "CLQ2"
            "CLQ3"
            "CLQ4"
            "HopscotchCNe"
            "LHCNe"
            "SHCNe"
            "ASHCNe"
            "UPFD"
        ],[
            "Old"
            "OldStrang"
            "New"
            "NewStrang"
        ]);
    end

%     % default values
%     color = [0.0000, 0.1170, 0.8810];
%     style = '-';
%     width = 1.4;
%     marker = 'o';

    % find solver and set return values
    solver = findSolver;
    color = DIFFUSION_STRUCT.(solver).color;
    marker = DIFFUSION_STRUCT.(solver).marker;
    solverID = DIFFUSION_STRUCT.(solver).id;

    % find treatment and set return values
    treatment = findTreatment;
    style = TREATMENT_STRUCT.(treatment).style;
    width = TREATMENT_STRUCT.(treatment).width;
    treatmentID = TREATMENT_STRUCT.(treatment).id;


    function solver = findSolver()
        persistent SOLVERS
        if isempty (SOLVERS)
            SOLVERS = convertCharsToStrings(fieldnames(DIFFUSION_STRUCT))';
        end
        % finding solver by longest match
        matches = SOLVERS(arrayfun(@(s) startsWith(algName, s), SOLVERS));
        assert(~isempty(matches), 'Unknown solver: %s', algName)
        [~, k] = max(strlength(matches));
        solver = matches(k);
    end
    
    function treatment = findTreatment()
        persistent TREATMENTS
        if isempty(TREATMENTS)
            TREATMENTS = convertCharsToStrings(fieldnames(TREATMENT_STRUCT))';
        end
        % finding treatment by longest match
        matches = TREATMENTS(arrayfun(@(t) endsWith(algName, t), TREATMENTS));
        assert(~isempty(matches), 'Unknown treatment: %s', algName)
        [~, k] = max(strlength(matches));
        treatment = matches(k);
    end
end

function [diffusionStruct, treatmentStruct] = buildStyleTable(diffusionSolvers, nonlinTreatments)
    COLORS = [...
        0.0000 0.1170, 0.8810; ...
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
    LINESTYLES = {'-', '--', ':', '-.'};
    LINEWIDTHS = [1.4, 1.9, 2.8, 2.3];
    MARKERS = ...
        {'o', 'x', '+', '*', '^', 'v',...
        '<', '>', 's', 'd', 'p', 'h'};
    
    diffusionStruct = struct;
    treatmentStruct = struct;
    ncolors = size(COLORS,1);
    nmarkers = numel(MARKERS);
    i = 1; j = 1;
    for n = 1 : numel(diffusionSolvers)
        solver = diffusionSolvers(n);
        diffusionStruct.(solver) = struct(...
            'color', COLORS(i,:),...
            'marker', MARKERS{j},...
            'id', n...
        );
        i = mod(i,ncolors)+1;
        j = mod(j,nmarkers)+1;
    end

    ncolors = numel(LINESTYLES);
    assert(isequal(ncolors, numel(LINEWIDTHS)))
    i = 1;
    for n = 1 : numel(nonlinTreatments)
        treatment = nonlinTreatments(n);
        treatmentStruct.(treatment) = struct(...
            'style', LINESTYLES{i},...
            'width', LINEWIDTHS(i),...
            'id', n...
        );
        i = mod(i,ncolors)+1;
    end
end