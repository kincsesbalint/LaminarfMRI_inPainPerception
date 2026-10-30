function plotSubjectLayerTSNR( ...
    runTSNR, eventTSNR, conditionOrder, conditionColors, outputFolder)
% Creates two figures for one participant:
%
%   1. Whole-run tSNR by layer.
%   2. Event tSNR by layer and pain condition.

    if isempty(runTSNR)
        warning('runTSNR is empty.');
        return
    end

    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end

    subjectIDs = unique(string(runTSNR.SubjectID));

    if numel(subjectIDs) ~= 1
        error('plotSubjectLayerTSNR expects data from one subject.');
    end

    subjectID = subjectIDs(1);
    safeSubjectID = regexprep(char(subjectID), '[^\w-]', '_');

    conditionOrder = string(conditionOrder(:));

    %% =============================================================
    % Figure 1: Whole-run tSNR
    % ==============================================================

    runs   = unique(string(runTSNR.Run), 'stable');
    layers = unique(runTSNR.Layer);
    layers = sort(layers);

    runMatrix = nan(numel(runs), numel(layers));

    for r = 1:numel(runs)
        for l = 1:numel(layers)

            selected = ...
                string(runTSNR.Run) == runs(r) & ...
                runTSNR.Layer == layers(l);

            runMatrix(r,l) = mean( ...
                runTSNR.TSNR(selected), 'omitnan');
        end
    end

    subjectRunMean = mean(runMatrix, 1, 'omitnan');

    fig1 = figure( ...
        'Color', 'w', ...
        'Position', [100 100 850 600]);

    ax1 = axes(fig1);
    hold(ax1, 'on');

    % Individual runs
    for r = 1:numel(runs)
        plot(ax1, layers, runMatrix(r,:), ...
            '-', ...
            'Color', [0.75 0.75 0.75], ...
            'LineWidth', 1, ...
            'DisplayName', char(runs(r)));
    end

    % Participant mean across runs
    plot(ax1, layers, subjectRunMean, ...
        '-o', ...
        'Color', [0 0.4470 0.7410], ...
        'MarkerFaceColor', [0 0.4470 0.7410], ...
        'LineWidth', 2.5, ...
        'MarkerSize', 5, ...
        'DisplayName', 'Mean across runs');

    xlabel(ax1, 'Layer');
    ylabel(ax1, 'tSNR');

    title(ax1, ...
        "Layer-dependent tSNR: Subject " + subjectID, ...
        'Interpreter', 'none');

    xticks(ax1, layers);
    xlim(ax1, [min(layers) max(layers)]);

    grid(ax1, 'on');
    box(ax1, 'off');

    legend(ax1, ...
        'Location', 'best', ...
        'Interpreter', 'none');

    exportgraphics(fig1, ...
        fullfile(outputFolder, ...
        ['tSNR_layers_subject_' safeSubjectID '.png']), ...
        'Resolution', 300);

    savefig(fig1, ...
        fullfile(outputFolder, ...
        ['tSNR_layers_subject_' safeSubjectID '.fig']));

    %% =============================================================
    % Figure 2: Event tSNR by pain condition
    % ==============================================================

    if isempty(eventTSNR)
        warning('eventTSNR is empty for subject %s.', subjectID);
        return
    end

    % First average events within each run, condition, and layer.
    runConditionMean = collapseTableMean( ...
        eventTSNR, ...
        {'SubjectID', 'Run', 'Condition', 'Layer'}, ...
        'TSNR');

    % Then average runs, giving every run equal weight.
    subjectConditionMean = collapseTableMean( ...
        runConditionMean, ...
        {'SubjectID', 'Condition', 'Layer'}, ...
        'MeanValue');

    fig2 = figure( ...
        'Color', 'w', ...
        'Position', [100 100 900 600]);

    ax2 = axes(fig2);
    hold(ax2, 'on');

    for c = 1:numel(conditionOrder)

        condition = conditionOrder(c);

        values = nan(numel(layers), 1);

        for l = 1:numel(layers)

            selected = ...
                string(subjectConditionMean.Condition) == condition & ...
                subjectConditionMean.Layer == layers(l);

            if any(selected)
                values(l) = mean( ...
                    subjectConditionMean.MeanValue(selected), ...
                    'omitnan');
            end
        end

        plot(ax2, layers, values, ...
            '-o', ...
            'Color', conditionColors(c,:), ...
            'MarkerFaceColor', conditionColors(c,:), ...
            'LineWidth', 2, ...
            'MarkerSize', 5, ...
            'DisplayName', char(condition));
    end

    xlabel(ax2, 'Layer');
    ylabel(ax2, 'Event-specific tSNR');

    title(ax2, ...
        "Layer-dependent event tSNR: Subject " + subjectID, ...
        'Interpreter', 'none');

    xticks(ax2, layers);
    xlim(ax2, [min(layers) max(layers)]);

    grid(ax2, 'on');
    box(ax2, 'off');

    legend(ax2, ...
        'Location', 'eastoutside', ...
        'Interpreter', 'none');

    exportgraphics(fig2, ...
        fullfile(outputFolder, ...
        ['tSNR_event_conditions_subject_' safeSubjectID '.png']), ...
        'Resolution', 300);

    savefig(fig2, ...
        fullfile(outputFolder, ...
        ['tSNR_event_conditions_subject_' safeSubjectID '.fig']));
end