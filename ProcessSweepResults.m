load(fullfile("SweepRuns", "SweapSummary.mat"))
ERROR_TYPES = struct('Abs', "Aggregated Absolute Error", 'Rel', "Aggregated Relative Error");

parameterName = 'Delta';  % Set this name properly before executing script! (otherwise you'll have no clue why it does not work...)
errorType = 'Abs';

[x, s] = sort([parameterTable.(parameterName)]);
algorithmNames = convertCharsToStrings(fieldnames(agE));

figure
hold on

for algorithm = algorithmNames'
    y = agE.(algorithm).(errorType);
    y = y(s);
    [solver, treatment, color, lineStyle, lineWidth, marker, ~, ~] = DetectAlgorithmNGetPlotstyle(algorithm);
    semilogx(x(:), y(:), 'DisplayName', AlgDispName(algorithm), ...
        'Color', color, 'LineStyle', lineStyle, 'LineWidth', lineWidth, 'Marker', marker)
end

hold off
set(gca, 'XScale', 'log')
grid on
xlabel(parameterName, 'Interpreter', 'none')
ylabel(ERROR_TYPES.(errorType))
legend('Location', 'best')

function dispName = AlgDispName(algname)

    dispName = algname;
    
    % Diffusion solver names
    dispName = strrep(dispName, 'HopscotchCNe', 'OOEH-CNe');
    dispName = strrep(dispName, 'ASHCNe',       'ASH-CNe');
    dispName = strrep(dispName, 'SHCNe',        'SH-CNe');
    dispName = strrep(dispName, 'LHCNe',        'LH-CNe');
    
    % Nonlinear treatment names
    dispName = strrep(dispName, 'New', ' ');
    dispName = strrep(dispName, 'Old', ' Old-');
    
    % If Strang is not present, append Lie
    if ~contains(dispName, 'Strang')
        dispName = strcat(dispName, 'Lie');
    end

end