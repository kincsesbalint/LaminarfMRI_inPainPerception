function outputTable = collapseTableMean( ...
    inputTable, groupingVariables, valueVariable)
% Average a numeric variable within combinations of grouping variables.

    groupingVariables = string(groupingVariables);
    valueVariable = char(valueVariable);

    [groupIndex, groupTable] = findgroups( ...
        inputTable(:, cellstr(groupingVariables)));

    meanValue = splitapply( ...
        @(x) mean(x, 'omitnan'), ...
        inputTable.(valueVariable), ...
        groupIndex);

    outputTable = groupTable;
    outputTable.MeanValue = meanValue;
end