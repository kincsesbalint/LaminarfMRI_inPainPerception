function [runTSNR, eventTSNR] = calculateLayerTSNR( ...
    tmpdata, tmtimingfile, TR, subjectID, runNames)
% calculateLayerTSNR
%
% INPUT
%   tmpdata:
%       Cell array with one entry per run.
%       Dimensions of each entry:
%           vertices × layers × time
%
%   tmtimingfile:
%       Cell array containing one timing table or timing-file path per run.
%
%   TR:
%       Scalar TR shared by all runs, or one TR per run.
%
%   subjectID:
%       Participant identifier.
%
%   runNames:
%       One run name per run, e.g. ["run1","run2","run3"].
%
% OUTPUT
%   runTSNR:
%       One row per subject × run × layer.
%
%   eventTSNR:
%       One row per subject × run × pain event × layer.
%
% Vertices are averaged before tSNR is calculated:
%
%   mean signal across vertices
%   tSNR = temporal mean / temporal standard deviation

    if ~iscell(tmpdata)
        error('tmpdata must be a cell array with one entry per run.');
    end

    if ~iscell(tmtimingfile)
        error('tmtimingfile must be a cell array.');
    end

    nRuns = numel(tmpdata);

    if numel(tmtimingfile) ~= nRuns
        error(['tmpdata contains %d runs but tmtimingfile contains ' ...
               '%d entries.'], nRuns, numel(tmtimingfile));
    end

    subjectID = string(subjectID);

    if nargin < 5 || isempty(runNames)
        runNames = "run" + string((1:nRuns)');
    else
        runNames = string(runNames(:));
    end

    if numel(runNames) ~= nRuns
        error('runNames must contain one name per run.');
    end

    if isscalar(TR)
        TR = repmat(double(TR), nRuns, 1);
    else
        TR = double(TR(:));
    end

    if numel(TR) ~= nRuns
        error('TR must be scalar or contain one value per run.');
    end

    %% Output columns

    runSubject  = strings(0,1);
    runLabel    = strings(0,1);
    runLayer    = zeros(0,1);
    runFrames   = zeros(0,1);
    runVertices = zeros(0,1);
    runValue    = nan(0,1);

    eventSubject = strings(0,1);
    eventRun     = strings(0,1);
    eventNumber  = zeros(0,1);
    eventRow     = zeros(0,1);
    eventCond    = strings(0,1);
    eventOnset   = zeros(0,1);
    eventDur     = zeros(0,1);
    eventFrames  = zeros(0,1);
    eventLayer   = zeros(0,1);
    eventValue   = nan(0,1);

    %% Process runs

    for r = 1:nRuns

        data = tmpdata{r};

        if isempty(data)
            warning('Data are empty for subject %s, %s.', ...
                subjectID, runNames(r));
            continue
        end

        if ~isnumeric(data) || ndims(data) ~= 3
            error(['tmpdata{%d} must be a numeric array with dimensions ' ...
                   'vertices × layers × time.'], r);
        end

        nVertices = size(data, 1);
        nLayers   = size(data, 2);
        nFrames   = size(data, 3);

        fprintf(['Subject %s, %s: %d vertices, %d layers, ' ...
                 '%d frames\n'], ...
            subjectID, runNames(r), ...
            nVertices, nLayers, nFrames);

        %% Average vertices before calculating tSNR

        % Result before reshape: 1 × layers × time
        vertexAverage = mean(data, 1, 'omitnan');

        % Result after reshape: layers × time
        layerTimeSeries = reshape( ...
            vertexAverage, nLayers, nFrames);

        %% Whole-run tSNR

        wholeRunTSNR = calculateTSNRRows(layerTimeSeries);

        for layer = 1:nLayers

            runSubject(end+1,1)  = subjectID;
            runLabel(end+1,1)    = runNames(r);
            runLayer(end+1,1)    = layer;
            runFrames(end+1,1)   = nFrames;
            runVertices(end+1,1) = nVertices;
            runValue(end+1,1)    = wholeRunTSNR(layer);
        end

        %% Read event timing information

        events = readTimingInput(tmtimingfile{r});

        requiredVariables = ["onset", "duration", "trial_type"];

        if ~all(ismember( ...
                requiredVariables, ...
                string(events.Properties.VariableNames)))

            error(['Timing information for %s must contain onset, ' ...
                   'duration, and trial_type.'], runNames(r));
        end

        events.onset = numericColumn(events.onset);
        events.duration = numericColumn(events.duration);
        events.trial_type = string(events.trial_type);

        %% Select pain events

        painRows = find(startsWith( ...
            events.trial_type, "pain_", ...
            'IgnoreCase', true));

        % Volume midpoint relative to beginning of the run
        frameMidpoints = ((0:nFrames-1)' + 0.5) * TR(r);

        for e = 1:numel(painRows)

            timingRow = painRows(e);

            condition = events.trial_type(timingRow);
            onset     = events.onset(timingRow);
            duration  = events.duration(timingRow);
            eventEnd  = onset + duration;

            % Select frames whose midpoint occurs inside the event
            selectedFrames = find( ...
                frameMidpoints >= onset & ...
                frameMidpoints < eventEnd);

            nSelectedFrames = numel(selectedFrames);

            if nSelectedFrames >= 2

                eventTimeSeries = ...
                    layerTimeSeries(:, selectedFrames);

                currentEventTSNR = ...
                    calculateTSNRRows(eventTimeSeries);

            else
                currentEventTSNR = nan(nLayers, 1);

                warning(['Subject %s, %s, event row %d has fewer ' ...
                         'than two selected frames.'], ...
                    subjectID, runNames(r), timingRow);
            end

            for layer = 1:nLayers

                eventSubject(end+1,1) = subjectID;
                eventRun(end+1,1)     = runNames(r);
                eventNumber(end+1,1)  = e;
                eventRow(end+1,1)     = timingRow;
                eventCond(end+1,1)    = condition;
                eventOnset(end+1,1)   = onset;
                eventDur(end+1,1)     = duration;
                eventFrames(end+1,1)  = nSelectedFrames;
                eventLayer(end+1,1)   = layer;
                eventValue(end+1,1)   = currentEventTSNR(layer);
            end
        end
    end

    %% Output tables

    runTSNR = table( ...
        runSubject, ...
        runLabel, ...
        runLayer, ...
        runFrames, ...
        runVertices, ...
        runValue, ...
        'VariableNames', { ...
            'SubjectID', ...
            'Run', ...
            'Layer', ...
            'NumberFrames', ...
            'NumberVertices', ...
            'TSNR'});

    eventTSNR = table( ...
        eventSubject, ...
        eventRun, ...
        eventNumber, ...
        eventRow, ...
        eventCond, ...
        eventOnset, ...
        eventDur, ...
        eventFrames, ...
        eventLayer, ...
        eventValue, ...
        'VariableNames', { ...
            'SubjectID', ...
            'Run', ...
            'EventNumber', ...
            'EventTableRow', ...
            'Condition', ...
            'Onset', ...
            'Duration', ...
            'NumberEventFrames', ...
            'Layer', ...
            'TSNR'});

    runTSNR = sortrows( ...
        runTSNR, {'SubjectID', 'Run', 'Layer'});

    eventTSNR = sortrows( ...
        eventTSNR, ...
        {'SubjectID', 'Run', 'EventNumber', 'Layer'});
end

function tsnr = calculateTSNRRows(timeSeries)
% timeSeries:
%   layers × time

    nLayers = size(timeSeries, 1);
    tsnr = nan(nLayers, 1);

    for layer = 1:nLayers

        values = timeSeries(layer, :);
        values = values(isfinite(values));

        if numel(values) < 2
            continue
        end

        temporalMean = mean(values);
        temporalSD   = std(values, 0);

        if temporalSD > 0
            tsnr(layer) = temporalMean / temporalSD;
        end
    end
end


function events = readTimingInput(timingInput)
% Accept either an existing table or a path to a timing file.

    if istable(timingInput)
        events = timingInput;
        return
    end

    if iscell(timingInput)

        if numel(timingInput) ~= 1
            error('Each timing-file cell must contain exactly one entry.');
        end

        timingInput = timingInput{1};
    end

    timingFile = char(string(timingInput));

    if ~isfile(timingFile)
        error('Timing file not found: %s', timingFile);
    end

    [~,~,extension] = fileparts(timingFile);

    switch lower(extension)

        case '.tsv'
            events = readtable( ...
                timingFile, ...
                'FileType', 'text', ...
                'Delimiter', '\t', ...
                'VariableNamingRule', 'preserve');

        case '.csv'
            events = readtable( ...
                timingFile, ...
                'VariableNamingRule', 'preserve');

        otherwise
            events = readtable( ...
                timingFile, ...
                'FileType', 'text', ...
                'VariableNamingRule', 'preserve');
    end
end


function values = numericColumn(values)

    if isnumeric(values)
        values = double(values);
    else
        values = str2double(string(values));
    end

    values = values(:);
end

