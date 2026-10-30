function output = calculateLayerTSNRByRunAndEvent( ...
    dataParts, runLengths, eventsByRun, TR, ...
    subjectID, runNames, outputFolder, partNames)
% calculateLayerTSNRByRunAndEvent
%
% Calculates:
%   1. Layer-dependent tSNR using the complete time series of each run.
%   2. Layer-dependent tSNR for each individual pain event.
%
% INPUTS
% -------------------------------------------------------------------------
% dataParts:
%   Cell array of numeric arrays. Each array must have dimensions:
%
%       spatial locations × layers × concatenated time
%
%   For example:
%
%       dataParts{1} = left hemisphere
%       dataParts{2} = right hemisphere
%
% runLengths:
%   Number of retained volumes in each run.
%   The sum must equal size(dataParts{h},3).
%
% eventsByRun:
%   Cell array with one event table per run. Each table requires:
%
%       onset
%       duration
%       trial_type
%
% TR:
%   One TR in seconds, or one TR for each run.
%
% subjectID:
%   Participant identifier.
%
% runNames:
%   Run names, for example ["run1","run2","run3"].
%
% outputFolder:
%   Folder for CSV output.
%
% partNames:
%   Optional labels, for example ["left","right"].
%
% OUTPUT
% -------------------------------------------------------------------------
% output.runPart:
%   Run-level tSNR by data part and layer.
%
% output.runCombined:
%   Run-level tSNR combining all data parts.
%
% output.eventPart:
%   Event-level tSNR by data part and layer.
%
% output.eventCombined:
%   Event-level tSNR combining all data parts.
%
% Notes:
%   tSNR is first calculated at each spatial location:
%
%       temporal mean / temporal standard deviation
%
%   These spatial tSNR values are then summarized within each layer.

    %% Input preparation

    if nargin < 8 || isempty(partNames)
        partNames = "part" + string((1:numel(dataParts))');
    end

    if nargin < 7 || isempty(outputFolder)
        outputFolder = pwd;
    end

    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end

    if isnumeric(dataParts)
        dataParts = {dataParts};
    end

    if ~iscell(dataParts)
        error('dataParts must be a numeric array or a cell array.');
    end

    subjectID = string(subjectID);
    runLengths = double(runLengths(:)');
    runNames = string(runNames(:));
    partNames = string(partNames(:));

    nRuns  = numel(runLengths);
    nParts = numel(dataParts);

    if numel(runNames) ~= nRuns
        error('The number of runNames must equal the number of runLengths.');
    end

    if numel(eventsByRun) ~= nRuns
        error(['eventsByRun must contain one event table for each run. ' ...
               'Expected %d tables but found %d.'], ...
               nRuns, numel(eventsByRun));
    end

    if numel(partNames) ~= nParts
        error('The number of partNames must equal the number of data parts.');
    end

    if isscalar(TR)
        TR = repmat(double(TR), nRuns, 1);
    else
        TR = double(TR(:));
    end

    if numel(TR) ~= nRuns
        error('TR must be scalar or contain one value for every run.');
    end

    if any(runLengths <= 0) || ...
            any(runLengths ~= round(runLengths))
        error('runLengths must contain positive integers.');
    end

    %% Check data dimensions

    nonemptyParts = find(~cellfun(@isempty, dataParts));

    if isempty(nonemptyParts)
        error('All entries in dataParts are empty.');
    end

    firstPart = nonemptyParts(1);
    nLayers = size(dataParts{firstPart}, 2);
    totalTimePoints = size(dataParts{firstPart}, 3);

    if sum(runLengths) ~= totalTimePoints
        error([ ...
            'The run lengths sum to %d, but the data contain %d time ' ...
            'points. Use retained-volume run lengths that match the data.'], ...
            sum(runLengths), totalTimePoints);
    end

    for h = 1:nParts

        data = dataParts{h};

        if isempty(data)
            continue
        end

        if ndims(data) ~= 3
            error(['dataParts{%d} must have dimensions: ' ...
                   'spatial locations × layers × time.'], h);
        end

        if size(data, 2) ~= nLayers
            error('All data parts must have the same number of layers.');
        end

        if size(data, 3) ~= totalTimePoints
            error('All data parts must have the same number of time points.');
        end
    end

    %% Run boundaries in the concatenated data

    runEnd = cumsum(runLengths);
    runStart = [1, runEnd(1:end-1) + 1];

    %% Output row containers

    runPartRows     = cell(0, 11);
    runCombinedRows = cell(0, 10);

    eventPartRows     = cell(0, 17);
    eventCombinedRows = cell(0, 16);

    %% Process runs

    for r = 1:nRuns

        runName = runNames(r);
        runIndex = runStart(r):runEnd(r);
        currentTR = TR(r);

        fprintf('Subject %s, %s: volumes %d-%d\n', ...
            subjectID, runName, runIndex(1), runIndex(end));

        % One cell for every part and layer. Values are spatial tSNR.
        wholeRunTSNR = cell(nParts, nLayers);

        %% ---------------------------------------------------------
        % Whole-run tSNR, independent of events
        % ----------------------------------------------------------

        for h = 1:nParts

            data = dataParts{h};

            if isempty(data)
                continue
            end

            runData = data(:, :, runIndex);

            [tsnrMap, validTimeCount] = calculateTSNRMap(runData);

            for layer = 1:nLayers

                layerTSNR = tsnrMap(:, layer);
                layerTSNR = layerTSNR(isfinite(layerTSNR));

                wholeRunTSNR{h, layer} = layerTSNR;

                [meanTSNR, medianTSNR, sdTSNR, nSpatial] = ...
                    summarizeTSNR(layerTSNR);

                nValidTimeMin = min(validTimeCount(:, layer), [], 'omitnan');
                nValidTimeMax = max(validTimeCount(:, layer), [], 'omitnan');

                runPartRows(end+1, :) = { ...
                    char(subjectID), ...
                    char(runName), ...
                    char(partNames(h)), ...
                    layer, ...
                    runLengths(r), ...
                    nSpatial, ...
                    meanTSNR, ...
                    medianTSNR, ...
                    sdTSNR, ...
                    nValidTimeMin, ...
                    nValidTimeMax}; %#ok<AGROW>
            end
        end

        % Combine spatial tSNR values from all parts
        for layer = 1:nLayers

            combinedValues = [];

            for h = 1:nParts
                combinedValues = [
                    combinedValues
                    wholeRunTSNR{h, layer}
                ]; %#ok<AGROW>
            end

            [meanTSNR, medianTSNR, sdTSNR, nSpatial] = ...
                summarizeTSNR(combinedValues);

            runCombinedRows(end+1, :) = { ...
                char(subjectID), ...
                char(runName), ...
                layer, ...
                runLengths(r), ...
                nSpatial, ...
                meanTSNR, ...
                medianTSNR, ...
                sdTSNR, ...
                runIndex(1), ...
                runIndex(end)}; %#ok<AGROW>
        end

        %% ---------------------------------------------------------
        % Event-level tSNR
        % ----------------------------------------------------------

        events = eventsByRun{r};

        requiredVariables = {'onset', 'duration', 'trial_type'};

        if ~all(ismember(requiredVariables, ...
                events.Properties.VariableNames))
            error(['Event table for %s must contain onset, duration, ' ...
                   'and trial_type.'], runName);
        end

        eventConditions = string(events.trial_type);

        painRows = find(startsWith( ...
            eventConditions, "pain_", 'IgnoreCase', true));

        % Midpoint time of each volume relative to the beginning of this run
        frameMidpoint = ((0:runLengths(r)-1)' + 0.5) * currentTR;

        for eventCounter = 1:numel(painRows)

            eventRow = painRows(eventCounter);

            condition = eventConditions(eventRow);
            onset     = double(events.onset(eventRow));
            duration  = double(events.duration(eventRow));
            eventEnd  = onset + duration;

            % Select volumes by volume midpoint
            localEventIndices = find( ...
                frameMidpoint >= onset & ...
                frameMidpoint < eventEnd);

            % Ensure indices are inside the retained run
            localEventIndices = localEventIndices( ...
                localEventIndices >= 1 & ...
                localEventIndices <= runLengths(r));

            nEventFrames = numel(localEventIndices);

            if isempty(localEventIndices)
                warning([ ...
                    'No volumes selected for subject %s, %s, event row %d.'], ...
                    subjectID, runName, eventRow);
            end

            % Convert run-relative indices to concatenated-data indices
            globalEventIndices = ...
                runStart(r) - 1 + localEventIndices;

            eventTSNR = cell(nParts, nLayers);

            for h = 1:nParts

                data = dataParts{h};

                if isempty(data)
                    continue
                end

                if nEventFrames < 2
                    tsnrMap = nan(size(data,1), nLayers);
                    validTimeCount = zeros(size(data,1), nLayers);
                else
                    eventData = data(:, :, globalEventIndices);
                    [tsnrMap, validTimeCount] = ...
                        calculateTSNRMap(eventData);
                end

                for layer = 1:nLayers

                    layerTSNR = tsnrMap(:, layer);
                    layerTSNR = layerTSNR(isfinite(layerTSNR));

                    eventTSNR{h, layer} = layerTSNR;

                    [meanTSNR, medianTSNR, sdTSNR, nSpatial] = ...
                        summarizeTSNR(layerTSNR);

                    if isempty(validTimeCount)
                        nValidTimeMin = 0;
                        nValidTimeMax = 0;
                    else
                        nValidTimeMin = min( ...
                            validTimeCount(:, layer), [], 'omitnan');
                        nValidTimeMax = max( ...
                            validTimeCount(:, layer), [], 'omitnan');
                    end

                    eventPartRows(end+1, :) = { ...
                        char(subjectID), ...
                        char(runName), ...
                        eventCounter, ...
                        eventRow, ...
                        char(condition), ...
                        onset, ...
                        duration, ...
                        eventEnd, ...
                        localEventIndices(1:min(1,end)), ...
                        localEventIndices(max(1,end):end), ...
                        nEventFrames, ...
                        char(partNames(h)), ...
                        layer, ...
                        nSpatial, ...
                        meanTSNR, ...
                        medianTSNR, ...
                        sdTSNR}; %#ok<AGROW>
                end
            end

            % Combined spatial summary across data parts
            for layer = 1:nLayers

                combinedValues = [];

                for h = 1:nParts
                    combinedValues = [
                        combinedValues
                        eventTSNR{h, layer}
                    ]; %#ok<AGROW>
                end

                [meanTSNR, medianTSNR, sdTSNR, nSpatial] = ...
                    summarizeTSNR(combinedValues);

                if isempty(localEventIndices)
                    firstFrame = NaN;
                    lastFrame  = NaN;
                else
                    firstFrame = localEventIndices(1);
                    lastFrame  = localEventIndices(end);
                end

                eventCombinedRows(end+1, :) = { ...
                    char(subjectID), ...
                    char(runName), ...
                    eventCounter, ...
                    eventRow, ...
                    char(condition), ...
                    onset, ...
                    duration, ...
                    eventEnd, ...
                    firstFrame, ...
                    lastFrame, ...
                    nEventFrames, ...
                    layer, ...
                    nSpatial, ...
                    meanTSNR, ...
                    medianTSNR, ...
                    sdTSNR}; %#ok<AGROW>
            end
        end
    end

    %% Convert output rows into tables

    runPart = cell2table(runPartRows, ...
        'VariableNames', { ...
            'SubjectID', ...
            'Run', ...
            'DataPart', ...
            'Layer', ...
            'NumberRunFrames', ...
            'NumberSpatialSamples', ...
            'MeanTSNR', ...
            'MedianTSNR', ...
            'SD_TSNRAcrossSpatialSamples', ...
            'MinimumValidTimePoints', ...
            'MaximumValidTimePoints'});

    runCombined = cell2table(runCombinedRows, ...
        'VariableNames', { ...
            'SubjectID', ...
            'Run', ...
            'Layer', ...
            'NumberRunFrames', ...
            'NumberSpatialSamples', ...
            'MeanTSNR', ...
            'MedianTSNR', ...
            'SD_TSNRAcrossSpatialSamples', ...
            'FirstConcatenatedFrame', ...
            'LastConcatenatedFrame'});

    eventPart = cell2table(eventPartRows, ...
        'VariableNames', { ...
            'SubjectID', ...
            'Run', ...
            'EventNumber', ...
            'EventTableRow', ...
            'Condition', ...
            'Onset', ...
            'Duration', ...
            'EventEnd', ...
            'FirstRunFrame', ...
            'LastRunFrame', ...
            'NumberEventFrames', ...
            'DataPart', ...
            'Layer', ...
            'NumberSpatialSamples', ...
            'MeanTSNR', ...
            'MedianTSNR', ...
            'SD_TSNRAcrossSpatialSamples'});

    eventCombined = cell2table(eventCombinedRows, ...
        'VariableNames', { ...
            'SubjectID', ...
            'Run', ...
            'EventNumber', ...
            'EventTableRow', ...
            'Condition', ...
            'Onset', ...
            'Duration', ...
            'EventEnd', ...
            'FirstRunFrame', ...
            'LastRunFrame', ...
            'NumberEventFrames', ...
            'Layer', ...
            'NumberSpatialSamples', ...
            'MeanTSNR', ...
            'MedianTSNR', ...
            'SD_TSNRAcrossSpatialSamples'});

    %% Correct data types created by cell2table

    runPart.SubjectID = string(runPart.SubjectID);
    runPart.Run       = string(runPart.Run);
    runPart.DataPart  = string(runPart.DataPart);

    runCombined.SubjectID = string(runCombined.SubjectID);
    runCombined.Run       = string(runCombined.Run);

    eventPart.SubjectID = string(eventPart.SubjectID);
    eventPart.Run       = string(eventPart.Run);
    eventPart.Condition = string(eventPart.Condition);
    eventPart.DataPart  = string(eventPart.DataPart);

    eventCombined.SubjectID = string(eventCombined.SubjectID);
    eventCombined.Run       = string(eventCombined.Run);
    eventCombined.Condition = string(eventCombined.Condition);

    %% Sort tables

    runPart = sortrows(runPart, ...
        {'SubjectID', 'Run', 'DataPart', 'Layer'});

    runCombined = sortrows(runCombined, ...
        {'SubjectID', 'Run', 'Layer'});

    eventPart = sortrows(eventPart, ...
        {'SubjectID', 'Run', 'EventNumber', 'DataPart', 'Layer'});

    eventCombined = sortrows(eventCombined, ...
        {'SubjectID', 'Run', 'EventNumber', 'Layer'});

    %% Save CSV files

    safeSubjectID = regexprep(char(subjectID), '[^\w-]', '_');

    runPartFile = fullfile(outputFolder, ...
        ['tSNR_run_by_part_sub-' safeSubjectID '.csv']);

    runCombinedFile = fullfile(outputFolder, ...
        ['tSNR_run_combined_sub-' safeSubjectID '.csv']);

    eventPartFile = fullfile(outputFolder, ...
        ['tSNR_event_by_part_sub-' safeSubjectID '.csv']);

    eventCombinedFile = fullfile(outputFolder, ...
        ['tSNR_event_combined_sub-' safeSubjectID '.csv']);

    writetable(runPart, runPartFile);
    writetable(runCombined, runCombinedFile);
    writetable(eventPart, eventPartFile);
    writetable(eventCombined, eventCombinedFile);

    fprintf('\nSaved:\n');
    fprintf('%s\n', runPartFile);
    fprintf('%s\n', runCombinedFile);
    fprintf('%s\n', eventPartFile);
    fprintf('%s\n', eventCombinedFile);

    %% Return results

    output.runPart       = runPart;
    output.runCombined   = runCombined;
    output.eventPart     = eventPart;
    output.eventCombined = eventCombined;
end

function [tsnrMap, validTimeCount] = calculateTSNRMap(data)
% data dimensions:
%   spatial locations × layers × time
%
% tsnrMap dimensions:
%   spatial locations × layers

    validTimeCount = sum(isfinite(data), 3);

    temporalMean = mean(data, 3, 'omitnan');
    temporalSD   = std(data, 0, 3, 'omitnan');

    tsnrMap = temporalMean ./ temporalSD;

    % At least two observations are needed to estimate temporal SD
    invalid = ...
        validTimeCount < 2 | ...
        temporalSD <= 0 | ...
        ~isfinite(tsnrMap);

    tsnrMap(invalid) = NaN;
end


function [meanValue, medianValue, sdValue, nValues] = ...
    summarizeTSNR(values)

    values = values(:);
    values = values(isfinite(values));

    nValues = numel(values);

    if isempty(values)
        meanValue   = NaN;
        medianValue = NaN;
        sdValue     = NaN;
    else
        meanValue   = mean(values);
        medianValue = median(values);
        sdValue     = std(values);
    end
end