function paperNoChunkBehaviorPlot(noChunkFile)
% plots saved nonchunked popavg xc results by behavior
% excludes D043

% outputs:
%   1. separate 2x5 lag-vs-correlation figures
%        - one figure per animal
%        - each subpanel = one behavior
%
%   2. one summary 2x5 figure
%        - each subpanel = one behavior
%        - each panel contains all animals:
%            black dot = actual peak lag
%            slightly offset gray vertical line = null 95% range
%
%   3. separate 2x5 permutation histogram figures
%        - one figure per animal
%        - each subpanel = one behavior

% run:
% paperNoChunkBehaviorPlot

%% ---- default input file ----

if nargin < 1 || isempty(noChunkFile)
    noChunkFile = ...
        "X:\David\AnalysesData\nonchunked_xcorr_by_classifier_cortex_all6Sessions_saved.mat";
end

%% ---- export directory ----

saveDir = ...
    "X:\David\AnalysesData\InterneuronAnalyses\AA Paper Plots\no-chunk behaviors";

if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

%% ---- behaviors ----

behNums = 1:10;

behNames = { ...
    'climbdown', ...
    'climbup', ...
    'eating', ...
    'grooming', ...
    'jumpdown', ...
    'jumping', ...
    'rearing', ...
    'still', ...
    'walkflat', ...
    'walkgrid'};

% Sentence-case behavior labels for plots
behNamesPretty = { ...
    'Climb down', ...
    'Climb up', ...
    'Eating', ...
    'Grooming', ...
    'Jump down', ...
    'Jumping', ...
    'Rearing', ...
    'Still', ...
    'Walk flat', ...
    'Walk grid'};

%% ---- plot colors ----

origColor = [0 0 0];
corrCIColor = [0 0.2 0.6];
peakLagColor = [0.95 0.45 0.35];
lagCIColor = [0 0 0];
permHistColor = [0.3 0.6 0.8];

%% ---- plot formatting ----

titleFont = 10;
panelTitleFont = 10;
labelFont = 10;
tickFont = 10;
legendFont = 10;
axesLineWidth = 0.5;

%% ---- load data ----

A = load(noChunkFile, 'results');
R = A.results;

nSess = numel(R.sessions);
animalIDs = cell(1, nSess);

for i = 1:nSess

    a = regexp( ...
        R.sessions(i).baseDir, ...
        'D\d+', ...
        'match', ...
        'once');

    if isempty(a)
        a = sprintf('Session %d', i);
    end

    animalIDs{i} = a;
end

%% ---- remove D043 ----

keepSess = ~strcmpi(animalIDs, 'D043');

R.sessions = R.sessions(keepSess);
animalIDs = animalIDs(keepSess);

nSess = numel(R.sessions);

binSize = 0.001;

%% ---- summary storage: session x behavior ----

actualLagMat = nan(nSess, numel(behNums));
lagCIMatLo = nan(nSess, numel(behNums));
lagCIMatHi = nan(nSess, numel(behNums));
boutMat = nan(nSess, numel(behNums));
durMat = nan(nSess, numel(behNums));
isPeakCorrSigMat = false(nSess, numel(behNums));

fprintf('\n================ nonchunked behavior plots ================\n');


%% =========================================================
%  precompute common x-limits for lag-vs-correlation per animal
% ==========================================================

lagXLimBySess = nan(nSess, 2);

for s = 1:nSess

    allLagVals = [];

    for k = 1:numel(behNums)

        b = behNums(k);
        thisBeh = R.sessions(s).beh(b + 1);

        if isempty(thisBeh) || ...
                ~isfield(thisBeh, 'lagsSec') || ...
                isempty(thisBeh.lagsSec)

            continue
        end

        allLagVals = [ ...
            allLagVals; ...
            thisBeh.lagsSec(:)]; %#ok<AGROW>
    end

    allLagVals = allLagVals(~isnan(allLagVals));

    if ~isempty(allLagVals)

        lagXLimBySess(s,:) = [ ...
            min(allLagVals) ...
            max(allLagVals)];

    else

        lagXLimBySess(s,:) = [-0.5 0.5];

    end
end


%% =========================================================
%  precompute common y-limits for lag-vs-correlation per animal
% ==========================================================

corrYLimBySess = nan(nSess, 2);

for s = 1:nSess

    allCorrVals = [];

    for k = 1:numel(behNums)

        b = behNums(k);
        thisBeh = R.sessions(s).beh(b + 1);

        if isempty(thisBeh)
            continue
        end

        if isfield(thisBeh, 'xc') && ~isempty(thisBeh.xc)
            tmp = thisBeh.xc(:);
            tmp = tmp(~isnan(tmp));
            allCorrVals = [allCorrVals; tmp]; %#ok<AGROW>
        end

        if isfield(thisBeh, 'ctrlCorrCI') && ~isempty(thisBeh.ctrlCorrCI)
            tmp = thisBeh.ctrlCorrCI(:);
            tmp = tmp(~isnan(tmp));
            allCorrVals = [allCorrVals; tmp]; %#ok<AGROW>
        end
    end

    if isempty(allCorrVals)
        corrYLimBySess(s,:) = [-1 1];
    else
        yMin = min(allCorrVals);
        yMax = max(allCorrVals);

        if yMin == yMax
            yPad = 0.01;
        else
            yPad = 0.05 * (yMax - yMin);
        end

        corrYLimBySess(s,:) = [yMin - yPad yMax + yPad];
    end
end


%% =========================================================
%  precompute common x-limits and bin edges for permutation
%  histograms per animal
% ==========================================================

permXLimBySess = nan(nSess, 2);
permEdgesBySess = cell(nSess,1);

nHistBins = 24;

for s = 1:nSess

    allPermVals = [];
    allActualVals = [];

    for k = 1:numel(behNums)

        b = behNums(k);
        thisBeh = R.sessions(s).beh(b + 1);

        if isempty(thisBeh)
            continue
        end

        if isfield(thisBeh, 'permPeakLags') && ...
                ~isempty(thisBeh.permPeakLags)

            tmp = thisBeh.permPeakLags(:);
            tmp = tmp(~isnan(tmp));

            allPermVals = [ ...
                allPermVals; ...
                tmp]; %#ok<AGROW>
        end

        if isfield(thisBeh, 'peakLagSec') && ...
                ~isempty(thisBeh.peakLagSec) && ...
                ~isnan(thisBeh.peakLagSec)

            allActualVals = [ ...
                allActualVals; ...
                thisBeh.peakLagSec]; %#ok<AGROW>
        end
    end

    allVals = [ ...
        allPermVals; ...
        allActualVals];

    allVals = allVals(~isnan(allVals));

    if isempty(allVals)

        xMin = -0.02;
        xMax = 0.02;

    else

        xMin = min(allVals);
        xMax = max(allVals);

        if xMin == xMax
            xPad = 0.001;
        else
            xPad = 0.05 * (xMax - xMin);
        end

        xMin = xMin - xPad;
        xMax = xMax + xPad;
    end

    permXLimBySess(s,:) = [xMin xMax];

    permEdgesBySess{s} = linspace( ...
        xMin, ...
        xMax, ...
        nHistBins + 1);
end


%% =========================================================
%  precompute common y-limits for permutation histograms per animal
% ==========================================================

permYLimBySess = nan(nSess, 2);

for s = 1:nSess

    maxCount = 0;

    for k = 1:numel(behNums)

        b = behNums(k);
        thisBeh = R.sessions(s).beh(b + 1);

        if isempty(thisBeh) || ...
                ~isfield(thisBeh, 'permPeakLags') || ...
                isempty(thisBeh.permPeakLags)
            continue
        end

        permLags = thisBeh.permPeakLags(:);
        permLags = permLags(~isnan(permLags));

        if isempty(permLags)
            continue
        end

        counts = histcounts(permLags, permEdgesBySess{s});
        maxCount = max(maxCount, max(counts));
    end

    if maxCount == 0
        permYLimBySess(s,:) = [0 1];
    else
        permYLimBySess(s,:) = [0 1.05 * maxCount];
    end
end


%% =========================================================
%  plot 1: per-animal 2x5 lag vs. correlation
% ==========================================================

for s = 1:nSess

    figXC = figure( ...
        'Name', sprintf( ...
            '%s M1 lag vs. correlation', ...
            animalIDs{s}), ...
        'Color', 'w', ...
        'Position', [100 100 1500 650]);

    tile_lay1 = tiledlayout( ...
        2, 5, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    title(tile_lay1, ...
        sprintf('%s M1 lag vs. correlation', animalIDs{s}), ...
        'FontSize', titleFont, ...
        'FontWeight', 'bold');

    firstLegendDone = false;

    for k = 1:numel(behNums)

        b = behNums(k);
        thisBeh = R.sessions(s).beh(b + 1);

        nexttile(tile_lay1, k);
        hold on;

        if isempty(thisBeh) || ...
                ~isfield(thisBeh, 'timeIdx') || ...
                isempty(thisBeh.timeIdx) || ...
                ~isfield(thisBeh, 'xc') || ...
                isempty(thisBeh.xc) || ...
                ~isfield(thisBeh, 'lagsSec') || ...
                isempty(thisBeh.lagsSec)

            title(behNamesPretty{k}, ...
                'FontSize', panelTitleFont);

            axis off;
            continue
        end

        timeIdx = sort(thisBeh.timeIdx(:));

        if isempty(timeIdx)
            nBouts = 0;
        else
            nBouts = 1 + sum(diff(timeIdx) > 1);
        end

        durSec = numel(timeIdx) * binSize;

        lagsSec = thisBeh.lagsSec(:)';
        xc = thisBeh.xc(:)';
        peakLag = thisBeh.peakLagSec;
        corrCI = thisBeh.ctrlCorrCI;
        lagCI = thisBeh.lagCI;

        % Peak correlation is significant only if it falls outside the
        % 95% shift-control correlation bounds.
        if ~isempty(corrCI) && ...
                numel(corrCI) == 2 && ...
                ~any(isnan(corrCI)) && ...
                ~isempty(peakLag) && ...
                ~isnan(peakLag)

            [~, peakIdx] = min(abs(lagsSec - peakLag));
            peakCorr = xc(peakIdx);

            isPeakCorrSigMat(s,k) = ...
                peakCorr < corrCI(1) || peakCorr > corrCI(2);
        end

        actualLagMat(s,k) = peakLag;

        if ~isempty(lagCI) && ...
                numel(lagCI) == 2 && ...
                ~any(isnan(lagCI))

            lagCIMatLo(s,k) = lagCI(1);
            lagCIMatHi(s,k) = lagCI(2);
        end

        boutMat(s,k) = nBouts;
        durMat(s,k) = durSec;

        % Real cross-correlation
        hOrig = plot( ...
            lagsSec, ...
            xc, ...
            'Color', origColor, ...
            'LineWidth', 2);

        % Shift control correlation bounds
        hCorr25 = gobjects(1);
        hCorr97 = gobjects(1);

        if ~isempty(corrCI) && ...
                ~any(isnan(corrCI))

            hCorr25 = yline( ...
                corrCI(1), ...
                '--', ...
                'Color', corrCIColor, ...
                'LineWidth', 1.4);

            hCorr97 = yline( ...
                corrCI(2), ...
                '--', ...
                'Color', corrCIColor, ...
                'LineWidth', 1.4);
        end

        % Actual peak lag
        hPeak = xline( ...
            peakLag, ...
            '-', ...
            'Color', peakLagColor, ...
            'LineWidth', 1.8);

        % 95% permutation lag bounds
        hLag1 = gobjects(1);

        if ~isempty(lagCI) && ...
                ~any(isnan(lagCI))

            hLag1 = xline( ...
                lagCI(1), ...
                '--', ...
                'Color', lagCIColor, ...
                'LineWidth', 1.4);

            xline( ...
                lagCI(2), ...
                '--', ...
                'Color', lagCIColor, ...
                'LineWidth', 1.4);
        end

        xlim(lagXLimBySess(s,:));
        ylim(corrYLimBySess(s,:));

        xlabel( ...
            'Lag (seconds)', ...
            'FontSize', labelFont);

        ylabel( ...
            'Correlation', ...
            'FontSize', labelFont);

        title( ...
            behNamesPretty{k}, ...
            'FontSize', panelTitleFont);

        box off;

        set(gca, ...
            'FontSize', tickFont, ...
            'LineWidth', axesLineWidth, ...
            'TickDir', 'out', ...
            'TickLength', [0.025 0.025], ...
            'XColor', 'k', ...
            'YColor', 'k');

        if ~firstLegendDone

            legHandles = hOrig;
            legLabels = {'Real cross-correlation'};

            if isgraphics(hCorr25)

                legHandles(end+1) = hCorr25;
                legLabels{end+1} = ...
                    '2.5% shift control correlation';
            end

            if isgraphics(hCorr97)

                legHandles(end+1) = hCorr97;
                legLabels{end+1} = ...
                    '97.5% shift control correlation';
            end

            legHandles(end+1) = hPeak;
            legLabels{end+1} = ...
                'Actual peak lag';

            if isgraphics(hLag1)

                legHandles(end+1) = hLag1;
                legLabels{end+1} = ...
                    '95% permutation lag bounds';
            end

            lgd = legend( ...
                legHandles, ...
                legLabels, ...
                'Orientation', 'horizontal');

            lgd.Layout.Tile = 'south';
            lgd.FontSize = legendFont;
            lgd.Box = 'off';

            firstLegendDone = true;
        end
    end

    % Export this animal's lag-vs-correlation figure as vector PDF
    exportgraphics( ...
        figXC, ...
        fullfile( ...
            saveDir, ...
            sprintf('%s_lag_vs_correlation.pdf', animalIDs{s})), ...
        'ContentType', 'vector', ...
        'BackgroundColor', 'white');
end


%% =========================================================
%  plot 2: per-animal 2x5 permutation histograms
% ==========================================================

for s = 1:nSess

    figPerm = figure( ...
        'Name', sprintf( ...
            '%s peak lags vs. permutation distribution', ...
            animalIDs{s}), ...
        'Color', 'w', ...
        'Position', [100 100 1500 650]);

    tile_lay2 = tiledlayout( ...
        2, 5, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    title(tile_lay2, ...
        sprintf( ...
            '%s peak lags vs. permutation distribution', ...
            animalIDs{s}), ...
        'FontSize', titleFont, ...
        'FontWeight', 'bold');

    sharedLegendHandles = gobjects(4,1);
    legendSet = false;

    for k = 1:numel(behNums)

        b = behNums(k);
        thisBeh = R.sessions(s).beh(b + 1);

        nexttile(tile_lay2, k);
        hold on;

        if isempty(thisBeh) || ...
                ~isfield(thisBeh, 'timeIdx') || ...
                isempty(thisBeh.timeIdx) || ...
                ~isfield(thisBeh, 'permPeakLags') || ...
                isempty(thisBeh.permPeakLags)

            title( ...
                behNamesPretty{k}, ...
                'FontSize', panelTitleFont);

            axis off;
            continue
        end

        permLags = thisBeh.permPeakLags(:);
        permLags = permLags(~isnan(permLags));

        if isempty(permLags)

            title( ...
                behNamesPretty{k}, ...
                'FontSize', panelTitleFont);

            axis off;
            continue
        end

        hHist = histogram( ...
            permLags, ...
            'BinEdges', permEdgesBySess{s}, ...
            'FaceColor', permHistColor, ...
            'EdgeColor', 'none');

        prcLag = prctile( ...
            permLags, ...
            [2.5 97.5]);

        hCI1 = xline( ...
            prcLag(1), ...
            '--', ...
            'Color', [0.2 0.2 0.2], ...
            'LineWidth', 1.5);

        hCI2 = xline( ...
            prcLag(2), ...
            '--', ...
            'Color', [0.2 0.2 0.2], ...
            'LineWidth', 1.5);

        hPeak = xline( ...
            thisBeh.peakLagSec, ...
            '-', ...
            'Color', peakLagColor, ...
            'LineWidth', 1.8);

        if ~legendSet

            sharedLegendHandles(1) = hPeak;

            % Dummy patch so blue histogram appears correctly in legend
            hHistLegend = patch( ...
                nan, ...
                nan, ...
                permHistColor, ...
                'EdgeColor', 'none');

            sharedLegendHandles(2) = hHistLegend;
            sharedLegendHandles(3) = hCI1;
            sharedLegendHandles(4) = hCI2;

            legendSet = true;
        end

        xlim(permXLimBySess(s,:));
        ylim(permYLimBySess(s,:));

        xlabel( ...
            'Peak lag (s)', ...
            'FontSize', labelFont);

        ylabel( ...
            'Count', ...
            'FontSize', labelFont);

        title( ...
            behNamesPretty{k}, ...
            'FontSize', panelTitleFont);

        box off;

        set(gca, ...
            'FontSize', tickFont, ...
            'LineWidth', axesLineWidth, ...
            'TickDir', 'out', ...
            'TickLength', [0.025 0.025], ...
            'XColor', 'k', ...
            'YColor', 'k');
    end

    if legendSet

        lgd = legend( ...
            sharedLegendHandles, ...
            {'Actual peak lag', ...
             'Permuted peak lags', ...
             '2.5% permutation control lag', ...
             '97.5% permutation control lag'}, ...
            'Orientation', 'horizontal');

        lgd.Layout.Tile = 'south';
        lgd.FontSize = legendFont;
        lgd.Box = 'off';
    end

    % Export this animal's permutation figure as vector PDF
    exportgraphics( ...
        figPerm, ...
        fullfile( ...
            saveDir, ...
            sprintf('%s_permutation_distribution.pdf', animalIDs{s})), ...
        'ContentType', 'vector', ...
        'BackgroundColor', 'white');
end


%% =========================================================
%  plot 3: summary 2x5 figure with all animals in each behavior
% ==========================================================

figSummary = figure( ...
    'Name', ...
    'Actual peak lags vs. permutation control range', ...
    'Color', 'w', ...
    'Position', [100 100 1500 650]);

tile_lay3 = tiledlayout( ...
    2, 5, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

title(tile_lay3, ...
    'Actual peak lags vs. permutation control range', ...
    'FontSize', titleFont, ...
    'FontWeight', 'bold');

xBase = 1:nSess;
xOffsets = linspace(-0.18, 0.18, nSess);

%% ---- common y-limits across summary panels ----

summaryVals = [ ...
    actualLagMat(:); ...
    lagCIMatLo(:); ...
    lagCIMatHi(:)];

summaryVals = summaryVals(~isnan(summaryVals));

if isempty(summaryVals)

    summaryYLim = [-0.02 0.02];

else

    yMin = min(summaryVals);
    yMax = max(summaryVals);

    if yMin == yMax
        yPad = 0.001;
    else
        yPad = 0.05 * (yMax - yMin);
    end

    summaryYLim = [ ...
        yMin - yPad ...
        yMax + yPad];
end

for k = 1:numel(behNums)

    nexttile(tile_lay3, k);
    hold on;

    % Only include animals with a significant peak correlation
    sigSess = find(isPeakCorrSigMat(:,k));
    nSig = numel(sigSess);

    % Plot significant animals only, compressed together on x-axis
    for j = 1:nSig

        s = sigSess(j);
        xPlot = j;

        % Permutation control range
        if ~isnan(lagCIMatLo(s,k)) && ...
                ~isnan(lagCIMatHi(s,k))

            % Slight offset from actual peak-lag dot
            xci = xPlot + 0.08;

            line( ...
                [xci xci], ...
                [lagCIMatLo(s,k) lagCIMatHi(s,k)], ...
                'Color', [0.6 0.6 0.6], ...
                'LineWidth', 2);
        end

        % Actual peak lag
        if ~isnan(actualLagMat(s,k))

            plot( ...
                xPlot, ...
                actualLagMat(s,k), ...
                'ko', ...
                'MarkerFaceColor', 'k', ...
                'MarkerSize', 7);
        end
    end

    % Zero-lag reference line
    yline(0, 'k:');

    ylim(summaryYLim);

    % X-axis contains only animals significant for this behavior
    if nSig > 0
        xlim([0.5 nSig + 0.5]);
        xticks(1:nSig);
        xticklabels(animalIDs(sigSess));
    else
        xlim([0.5 1.5]);
        xticks([]);
    end

    ylabel( ...
        'Peak lag (s)', ...
        'FontSize', labelFont);

    title( ...
        behNamesPretty{k}, ...
        'FontSize', panelTitleFont);

    box off;
    grid off;

    set(gca, ...
        'FontSize', tickFont, ...
        'LineWidth', axesLineWidth, ...
        'TickDir', 'out', ...
        'TickLength', [0.025 0.025], ...
        'XColor', 'k', ...
        'YColor', 'k');
end

%% ---- shared summary legend ----

hActual = plot( ...
    nan, ...
    nan, ...
    'ko', ...
    'MarkerFaceColor', 'k', ...
    'MarkerSize', 7);

hNull = line( ...
    [nan nan], ...
    [nan nan], ...
    'Color', [0.6 0.6 0.6], ...
    'LineWidth', 2);

lgd = legend( ...
    [hActual hNull], ...
    {'Actual peak lag', ...
     'Permutation control range'}, ...
    'Orientation', 'horizontal');

lgd.Layout.Tile = 'south';
lgd.FontSize = legendFont;
lgd.Box = 'off';

% Export all-animal summary figure as vector PDF
exportgraphics( ...
    figSummary, ...
    fullfile( ...
        saveDir, ...
        'actual_peak_lags_vs_permutation_control_range.pdf'), ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');

fprintf('\nVector PDFs saved to:\n%s\n', saveDir);

%% =========================================================
%  NEW FIGURE B: all-animal cross-correlation per behavior
% ==========================================================

figB = figure('Name', 'All animals: M1 lag vs. correlation by behavior', 'Color', 'w', 'Position', [100 100 1500 650]);

tile_layB = tiledlayout(2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

title(tile_layB, 'All animals: M1 lag vs. correlation by behavior', 'FontSize', titleFont, 'FontWeight', 'bold');

individualColor = [0.7 0.7 0.7];
meanColor = [0 0 0];

% Common axis limits across all animals and behaviors
commonXLimsB = [min(lagXLimBySess(:,1)) max(lagXLimBySess(:,2))];

commonYLimsB = [min(corrYLimBySess(:,1)) max(corrYLimBySess(:,2))];

legendSetB = false;

for k = 1:numel(behNums)

    b = behNums(k);

    axB = nexttile(tile_layB, k);
    hold(axB, 'on');

    % Find first valid lag vector for this behavior
    summaryLagsB = [];

    for s = 1:nSess

        thisBeh = R.sessions(s).beh(b + 1);

        if isempty(thisBeh) || ~isfield(thisBeh, 'timeIdx') || ...
                isempty(thisBeh.timeIdx) || ...
                ~isfield(thisBeh, 'xc') || ...
                isempty(thisBeh.xc) || ...
                ~isfield(thisBeh, 'lagsSec') || ...
                isempty(thisBeh.lagsSec)

            continue;
        end

        summaryLagsB = thisBeh.lagsSec(:);
        break;

    end

    if isempty(summaryLagsB)

        title(behNamesPretty{k}, 'FontSize', panelTitleFont);

        axis off;
        continue;

    end

    % One column per animal
    allAnimalCorrsB = nan(numel(summaryLagsB), nSess);

    hIndividualB = gobjects(0,1);

    for s = 1:nSess

        thisBeh = R.sessions(s).beh(b + 1);

        if isempty(thisBeh) || ...
                ~isfield(thisBeh, 'timeIdx') || ...
                isempty(thisBeh.timeIdx) || ...
                ~isfield(thisBeh, 'xc') || ...
                isempty(thisBeh.xc) || ...
                ~isfield(thisBeh, 'lagsSec') || ...
                isempty(thisBeh.lagsSec)

            continue;
        end

        % Individual animal cross-correlation in gray
        hIndividualB(end+1,1) = plot(thisBeh.lagsSec, thisBeh.xc, 'Color', individualColor, 'LineWidth', 1.5);

        % Store cross-correlations on common lag vector
        if isequal(thisBeh.lagsSec(:), summaryLagsB)

            allAnimalCorrsB(:,s) = thisBeh.xc(:);

        else

            % Interpolate only if lag vectors differ
            allAnimalCorrsB(:,s) = interp1( ...
                thisBeh.lagsSec(:), ...
                thisBeh.xc(:), ...
                summaryLagsB, ...
                'linear', NaN);

        end

    end

    % Equally weighted mean across animals
    meanAnimalCorrB = mean(allAnimalCorrsB, 2, 'omitnan');

    % Mean cross-correlation in black
    hMeanB = plot(summaryLagsB, meanAnimalCorrB, 'Color', meanColor, 'LineWidth', 2.5);

    xlim(commonXLimsB);
    ylim(commonYLimsB);

    xlabel('Lag (seconds)', 'FontSize', labelFont);

    ylabel('Correlation', 'FontSize', labelFont);

    title(behNamesPretty{k}, 'FontSize', panelTitleFont);

    box off;
    grid off;

    set(gca, 'FontSize', tickFont, 'LineWidth', axesLineWidth, 'TickDir', 'out', 'TickLength', [0.025 0.025], 'XColor', 'k', 'YColor', 'k');

    if ~legendSetB && ~isempty(hIndividualB)

        legendHandlesB = [ ...
            hIndividualB(1) hMeanB];

        legendSetB = true;

    end

end

% Shared legend
if legendSetB

    lgdB = legend(legendHandlesB, {'Individual animals', 'Mean across animals'}, 'Orientation', 'horizontal');

    lgdB.Layout.Tile = 'south';
    lgdB.FontSize = legendFont;
    lgdB.Box = 'off';

end

% Export as vector PDF
exportgraphics(figB, fullfile(saveDir, 'all_animals_mean_lag_vs_correlation_by_behavior.pdf'), 'ContentType', 'vector', 'BackgroundColor', 'white');


%% =========================================================
%  NEW FIGURE C: consolidated peak-lag summary by behavior
% ==========================================================

figC = figure('Name', 'Actual peak lags vs. permutation control range by behavior', 'Color', 'w', 'Position', [100 100 1500 650]);

hold on;

% Spacing parameters
withinGroupSpacing = 0.65;
betweenGroupSpacing = 1.5;
dotLineOffset = 0.08;

nBeh = numel(behNums);

groupCenters = nan(1, nBeh);

currentX = 1;

for k = 1:nBeh

    % Preserve existing significant peak correlation criterion
    sigSess = find(isPeakCorrSigMat(:,k));
    nSig = numel(sigSess);

    % Reserve at least one position for each behavior
    nPositions = max(nSig, 1);

    % Closely spaced animal positions within this behavior
    xPositions = currentX + (0:nPositions-1) * withinGroupSpacing;

    % Center behavior label underneath group
    groupCenters(k) = mean(xPositions);

    for j = 1:nSig

        s = sigSess(j);

        xPlot = xPositions(j);

        % Permutation control range
        if ~isnan(lagCIMatLo(s,k)) && ~isnan(lagCIMatHi(s,k))

            % Slight offset from actual peak-lag dot
            xci = xPlot + dotLineOffset;

            line([xci xci], [lagCIMatLo(s,k) lagCIMatHi(s,k)], 'Color', [0.6 0.6 0.6], 'LineWidth', 2);

        end

        % Actual peak lag
        if ~isnan(actualLagMat(s,k))

            plot(xPlot, actualLagMat(s,k), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);

        end

    end

    % Leave larger gap before next behavior
    currentX = xPositions(end) + betweenGroupSpacing;

end

% Zero-lag reference line
yline(0, 'k:');

% Same y-limits as original summary dot plot
ylim(summaryYLim);

xlim([0.5 currentX - betweenGroupSpacing + 0.5]);

% One x-axis label per behavior
xticks(groupCenters);
xticklabels(behNamesPretty);

xlabel('Behavior', 'FontSize', labelFont);

ylabel('Peak lag (s)', 'FontSize', labelFont);

title('Actual peak lags vs. permutation control range by behavior', ...
    'FontSize', titleFont, ...
    'FontWeight', 'bold');

box off;
grid off;

set(gca, 'FontSize', tickFont, ...
    'LineWidth', axesLineWidth, ...
    'TickDir', 'out', ...
    'TickLength', [0.025 0.025], ...
    'XColor', 'k', ...
    'YColor', 'k');

% Legend handles
hActualC = plot(nan, nan, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);

hNullC = line([nan nan], [nan nan], 'Color', [0.6 0.6 0.6], 'LineWidth', 2);

legend([hActualC hNullC], ...
    {'Actual peak lag', ...
     'Permutation control range'}, ...
    'Location', 'southoutside', ...
    'Orientation', 'horizontal', ...
    'FontSize', legendFont, ...
    'Box', 'off');

% Export as vector PDF 
exportgraphics(figC, fullfile(saveDir, 'actual_peak_lags_vs_permutation_control_range_grouped.pdf'), 'ContentType', 'vector', 'BackgroundColor', 'white');

end
