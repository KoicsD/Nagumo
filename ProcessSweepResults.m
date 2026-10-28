load(fullfile("SweepRuns", "SweapSummary.mat"))
ERROR_TYPES = struct('Abs', "Aggregated Absolute Error", 'Rel', "Aggregated Relative Error");

parameterName = 'Delta';
errorType = 'Abs';

[x, s] = sort([parameterTable.(parameterName)]);
algorithmNames = convertCharsToStrings(fieldnames(agE));

figure
hold on

for algorithm = algorithmNames'
    y = agE.(algorithm).(errorType);
    y = y(s);
    [solver, treatment, color, lineStyle, lineWidth, marker, ~, ~] = DetectAlgorithmNGetPlotstyle(algorithm);
    semilogx(x(:), y(:), 'DisplayName', algorithm, ...
        'Color', color, 'LineStyle', lineStyle, 'LineWidth', lineWidth, 'Marker', marker)
end

hold off
set(gca, 'XScale', 'log')
grid on
xlabel(parameterName, 'Interpreter', 'none')
ylabel(ERROR_TYPES.(errorType))
legend('Location', 'best')
