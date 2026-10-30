function outputTable = calculateGroupStatistics( ...
    inputTable, groupingVariables, valueVariable)
% Calculate mean, SD, SEM, and sample size within groups.

    groupingVariables = string(groupingVariables);
    valueVariable = char(valueVariable);

    [groupIndex, groupTable] = findgroups( ...
        inputTable(:, cellstr(groupingVariables)));

    groupMean = splitapply( ...
        @(x) mean(x, 'omitnan'), ...
        inputTable.(valueVariable), groupIndex);

    groupSD = splitapply( ...
        @(x) std(x, 0, 'omitnan'), ...
        inputTable.(valueVariable), groupIndex);

    groupN = splitapply( ...
        @(x) sum(isfinite(x)), ...
        inputTable.(valueVariable), groupIndex);

    groupSEM = groupSD ./ sqrt(groupN);
    groupSEM(groupN < 2) = NaN;

    outputTable = groupTable;
    outputTable.Mean = groupMean;
    outputTable.SD   = groupSD;
    outputTable.SEM  = groupSEM;
    outputTable.N    = groupN;
end