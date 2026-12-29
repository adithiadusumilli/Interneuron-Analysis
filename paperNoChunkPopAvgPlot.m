function paperNoChunkPopAvgPlot(saveFile)
% plots saved non-chunked population-averaged cross-correlation outputs
% excludes D043 and exports paper-formatted vector PDFs

% run:
% paperNoChunkPopAvgPlot("X:\David\AnalysesData\InterneuronAnalyses\Lab Meeting Pres\6 animals run cross correlation, no chunking, pop-wise\runCrossCorrelation_savedOutputs_all6Animals.mat")

if nargin < 1 || isempty(saveFile)
    saveFile = ...
        "X:\David\AnalysesData\InterneuronAnalyses\Lab Meeting Pres\6 animals run cross correlation, no chunking, pop-wise\runCrossCorrelation_savedOutputs_all6Animals.mat";
end

S = load(saveFile);

xcorrResults = S.xcorrResults;
peakLags = S.peakLags;
peakCorrs = S.peakCorrs;
lagCIAll = S.lagCIAll;
permLagCell = S.permLagCell;

nSess = numel(peakLags);

if isfield(S, 'animalLabels')
    animalLabels = S.animalLabels;
else
    animalLabels = cell(1,nSess);
    for s = 1:nSess
        animalLabels{s} = sprintf('Session %d', s);
    end
end

if iscell(animalLabels)
    animalLabels = string(animalLabels);
end


%% ============================
%  remove D043
% ============================

keepSess = ~strcmpi(animalLabels, "D043");

animalLabels = animalLabels(keepSess);
peakLags = peakLags(keepSess);
peakCorrs = peakCorrs(keepSess);
lagCIAll = lagCIAll(keepSess,:);
permLagCell = permLagCell(keepSess);

% xcorrResults.sessions must be filtered as well
xcorrResults.sessions = xcorrResults.sessions(keepSess);

nSess = numel(peakLags);


%% ============================
%  export directory
% ============================

saveDir = ...
    "X:\David\AnalysesData\InterneuronAnalyses\AA Paper Plots\no-chunk popavg";

if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end


%% ============================
%  plot formatting
% ============================

origColor = [0 0 0];
corrCIColor = [0.2 0.2 0.2];
peakLagColor = [0.95 0.45 0.35];
permHistColor = [0.3 0.6 0.8];
lagCIColor = [0.6 0.6 0.6];
permBoundColor = [0.3 0.6 0.8];

legendFont = 10;
titleFont = 10;
labelFont = 10;
tickFont = 10;
axesLineWidth = 0.5;


%% ============================
%  common cross-correlation limits
% ============================

allLagVals = [];
allCorrVals = [];

for s = 1:nSess

    sess = xcorrResults.sessions(s);

    if isempty(sess.xc) || isempty(sess.lagsSec)
        continue;
    end

    lagTmp = sess.lagsSec(:);
    lagTmp = lagTmp(~isnan(lagTmp));

    xcTmp = sess.xc(:);
    xcTmp = xcTmp(~isnan(xcTmp));

    allLagVals = [allLagVals; lagTmp]; %#ok<AGROW>
    allCorrVals = [allCorrVals; xcTmp]; %#ok<AGROW>

    if isfield(sess, 'corrCI') && ...
            ~isempty(sess.corrCI)

        corrCITmp = sess.corrCI(:);
        corrCITmp = corrCITmp(~isnan(corrCITmp));

        allCorrVals = [ ...
            allCorrVals; ...
            corrCITmp]; %#ok<AGROW>
    end
end

if isempty(allLagVals)

    commonCorrXLim = [-0.5 0.5];

else

    xMinCorr = min(allLagVals);
    xMaxCorr = max(allLagVals);

    if xMinCorr == xMaxCorr
        xPadCorr = 0.001;
    else
        xPadCorr = 0.05 * ...
            (xMaxCorr - xMinCorr);
    end

    commonCorrXLim = [ ...
        xMinCorr - xPadCorr, ...
        xMaxCorr + xPadCorr];
end

if isempty(allCorrVals)

    commonCorrYLim = [-1 1];

else

    yMinCorr = min(allCorrVals);
    yMaxCorr = max(allCorrVals);

    if yMinCorr == yMaxCorr
        yPadCorr = 0.01;
    else
        yPadCorr = 0.05 * ...
            (yMaxCorr - yMinCorr);
    end

    commonCorrYLim = [ ...
        yMinCorr - yPadCorr, ...
        yMaxCorr + yPadCorr];
end


%% ============================
%  plot cross-correlation curves
% ============================

fig1 = figure( ...
    'Name', 'M1 lag vs. correlation', ...
    'Color', 'w', ...
    'Position', [100 100 1500 650]);

tile_lay = tiledlayout(1, nSess, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

title(tile_lay, ...
    'M1 lag vs. correlation', ...
    'FontSize', titleFont);

legendSet = false;

for s = 1:nSess

    nexttile(tile_lay, s);
    hold on;

    sess = xcorrResults.sessions(s);

    if isempty(sess.xc) || isempty(sess.lagsSec)
        title(sprintf('%s (missing)', animalLabels(s)), ...
            'FontSize', titleFont);
        axis off;
        continue;
    end

    hOrig = plot(sess.lagsSec, sess.xc, ...
        'Color', origColor, ...
        'LineWidth', 2);

    hPeak = xline(sess.peakLag, '-', ...
        'Color', peakLagColor, ...
        'LineWidth', 1.5);

    hCorr25 = yline(sess.corrCI(1), '--', ...
        'Color', corrCIColor, ...
        'LineWidth', 1);

    hCorr97 = yline(sess.corrCI(2), '--', ...
        'Color', corrCIColor, ...
        'LineWidth', 1);

    % Permutation peak-lag bounds (vertical blue dashed lines)
    hPerm25 = xline(lagCIAll(s,1), '--', ...
        'Color', permBoundColor, ...
        'LineWidth', 1.5);

    hPerm97 = xline(lagCIAll(s,2), '--', ...
        'Color', permBoundColor, ...
        'LineWidth', 1.5);

    xlim(commonCorrXLim);
    ylim(commonCorrYLim);

    xlabel('Lag (seconds)', ...
        'FontSize', labelFont);

    ylabel('Correlation', ...
        'FontSize', labelFont);

    title(animalLabels(s), ...
        'FontSize', titleFont);

    box off;

    set(gca, ...
        'FontSize', tickFont, ...
        'LineWidth', axesLineWidth, ...
        'TickDir', 'out', ...
        'TickLength', [0.025 0.025], ...
        'XColor', 'k', ...
        'YColor', 'k');

    if ~legendSet

        legendHandles = [ ...
            hOrig, ...
            hCorr25, ...
            hCorr97, ...
            hPeak, ...
            hPerm25, ...
            hPerm97];

        legendLabels = { ...
            'Real cross-correlation', ...
            '2.5% shift control correlation', ...
            '97.5% shift control correlation', ...
            'Actual peak lag', ...
            '2.5% permutation peak-lag bound', ...
            '97.5% permutation peak-lag bound'};

        lgd = legend( ...
            legendHandles, ...
            legendLabels, ...
            'Orientation', 'horizontal');

        lgd.Layout.Tile = 'south';
        lgd.FontSize = legendFont;
        lgd.Box = 'off';

        legendSet = true;
    end
end

% Export as vector PDF
exportgraphics(fig1, ...
    fullfile(saveDir, 'paper_cross_correlation.pdf'), ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');


%% ============================
%  summary peak lag + CI
% ============================

fig2 = figure( ...
    'Name', 'Actual peak lags vs. permutation control range', ...
    'Color', 'w', ...
    'Position', [100 100 1500 650]);

hold on;

xPos = 1:nSess;

hRange = gobjects(1);

for i = 1:nSess

    if ~any(isnan(lagCIAll(i,:)))

        hRange = line( ...
            [xPos(i) xPos(i)], ...
            lagCIAll(i,:), ...
            'Color', lagCIColor, ...
            'LineWidth', 2);
    end
end

hActual = scatter( ...
    xPos, ...
    peakLags, ...
    70, ...
    'k', ...
    'filled');

% Zero-lag reference line
yline(0, 'k:');

xlim([0.5 nSess + 0.5]);

xlabel('Animal', ...
    'FontSize', labelFont);

ylabel('Peak lag (s)', ...
    'FontSize', labelFont);

xticks(xPos);
xticklabels(cellstr(animalLabels));

title( ...
    'Actual peak lags vs. permutation control range', ...
    'FontSize', titleFont);

box off;

% No grid lines
grid off;

set(gca, ...
    'FontSize', tickFont, ...
    'LineWidth', axesLineWidth, ...
    'TickDir', 'out', ...
    'TickLength', [0.025 0.025], ...
    'XColor', 'k', ...
    'YColor', 'k');

if isgraphics(hRange)

    legend( ...
        [hActual hRange], ...
        {'Actual peak lag', ...
         'Permutation control range'}, ...
        'Location', 'southoutside', ...
        'Orientation', 'horizontal', ...
        'Box', 'off', ...
        'FontSize', legendFont);
end

fprintf('\n========== summary cortex ==========\n');

fprintf('peak lags (s):\n');
disp(peakLags);

fprintf('peak corrs:\n');
disp(peakCorrs);

fprintf('lag CIs (s):\n');
disp(lagCIAll);

% Export as vector PDF
exportgraphics(fig2, ...
    fullfile(saveDir, 'paper_peak_lag_summary.pdf'), ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');


%% ============================
%  common histogram limits
% ============================

allPermForLimits = cat(2, permLagCell{:});
allPermForLimits = ...
    allPermForLimits(~isnan(allPermForLimits));

allActualForLimits = ...
    peakLags(~isnan(peakLags));

if isempty(allPermForLimits) && ...
        isempty(allActualForLimits)

    commonXLim = [-0.5 0.5];

else

    allVals = [ ...
        allPermForLimits(:); ...
        allActualForLimits(:)];

    xMin = min(allVals);
    xMax = max(allVals);

    if xMin == xMax
        pad = 0.001;
    else
        pad = 0.05 * (xMax - xMin);
    end

    commonXLim = ...
        [xMin - pad, xMax + pad];
end

nBins = 24;

commonEdges = linspace( ...
    commonXLim(1), ...
    commonXLim(2), ...
    nBins + 1);


%% ============================
%  common histogram y-limits
% ============================

maxHistCount = 0;

for s = 1:nSess

    permLags = permLagCell{s};

    if isempty(permLags)
        continue;
    end

    permLags = permLags(~isnan(permLags));

    if isempty(permLags)
        continue;
    end

    counts = histcounts( ...
        permLags, ...
        commonEdges);

    if ~isempty(counts)
        maxHistCount = max( ...
            maxHistCount, ...
            max(counts));
    end
end

if maxHistCount == 0
    commonHistYLim = [0 1];
else
    commonHistYLim = ...
        [0 1.05 * maxHistCount];
end


%% ============================
%  per-animal permutation histograms
% ============================

fig3 = figure( ...
    'Name', 'Peak lags vs. permutation distribution', ...
    'Color', 'w', ...
    'Position', [100 100 1500 650]);

tile_lay2 = tiledlayout( ...
    1, nSess, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

title(tile_lay2, ...
    'Peak lags vs. permutation distribution', ...
    'FontSize', titleFont);

sharedLegendHandles = gobjects(4,1);
legendSet = false;

for s = 1:nSess

    ax = nexttile;
    hold(ax, 'on');

    permLags = permLagCell{s};
    permLags = permLags(~isnan(permLags));

    if isempty(permLags)

        title( ...
            sprintf('%s (no perms)', animalLabels(s)), ...
            'FontSize', titleFont);

        axis off;
        continue;
    end

    hHist = histogram(permLags, ...
        'BinEdges', commonEdges, ...
        'FaceColor', permHistColor, ...
        'EdgeColor', 'none');

    prcLag = prctile( ...
        permLags, ...
        [2.5 97.5]);

    hPrc1 = xline(prcLag(1), '--', ...
        'Color', corrCIColor, ...
        'LineWidth', 1.5);

    hPrc2 = xline(prcLag(2), '--', ...
        'Color', corrCIColor, ...
        'LineWidth', 1.5);

    hActual = xline(peakLags(s), '-', ...
        'Color', peakLagColor, ...
        'LineWidth', 1.5);

    if ~legendSet

        sharedLegendHandles(1) = hActual;

        sharedLegendHandles(2) = patch( ...
            nan, nan, permHistColor, ...
            'EdgeColor', 'none');

        sharedLegendHandles(3) = hPrc1;
        sharedLegendHandles(4) = hPrc2;

        legendSet = true;
    end

    xlim(commonXLim);
    ylim(commonHistYLim);

    xlabel('Peak lag (s)', ...
        'FontSize', labelFont);

    ylabel('Count', ...
        'FontSize', labelFont);

    title(animalLabels(s), ...
        'FontSize', titleFont);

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

    lgd2 = legend( ...
        sharedLegendHandles, ...
        {'Actual peak lag', ...
         'Permuted peak lags', ...
         '2.5% permutation control lag', ...
         '97.5% permutation control lag'}, ...
        'Orientation', 'horizontal');

    lgd2.Layout.Tile = 'south';
    lgd2.FontSize = legendFont;
    lgd2.Box = 'off';
end

% Export as vector PDF
exportgraphics(fig3, ...
    fullfile(saveDir, ...
    'paper_per_animal_permutation_distributions.pdf'), ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');


%% ============================
%  combined histogram
% ============================

allPermLags = cat(2, permLagCell{:});
allPermLags = ...
    allPermLags(~isnan(allPermLags));

fig4 = figure( ...
    'Name', ...
    'All animals: peak lags vs. permutation distribution', ...
    'Color', 'w', ...
    'Position', [100 100 1500 650]);

hold on;

hHist = histogram(allPermLags, ...
    'BinEdges', commonEdges, ...
    'FaceColor', permHistColor, ...
    'EdgeColor', 'none');

xlabel('Peak lag (s)', ...
    'FontSize', labelFont);

ylabel('Count', ...
    'FontSize', labelFont);

prcAll = prctile( ...
    allPermLags, ...
    [2.5 97.5]);

h2_5 = xline(prcAll(1), '--', ...
    'Color', corrCIColor, ...
    'LineWidth', 1.5);

h97_5 = xline(prcAll(2), '--', ...
    'Color', corrCIColor, ...
    'LineWidth', 1.5);

co = lines(nSess);
actualLines = gobjects(0,1);

for s = 1:nSess

    if ~isnan(peakLags(s))

        actualLines(end+1,1) = xline(peakLags(s), '-', 'Color', co(s,:), 'LineWidth', 1.5);
    end
end

xlim(commonXLim);

title('All animals: peak lags vs. permutation distribution', 'FontSize', titleFont);

box off;

set(gca, 'FontSize', tickFont, ...
    'LineWidth', axesLineWidth, ...
    'TickDir', 'out', ...
    'TickLength', [0.025 0.025], ...
    'XColor', 'k', ...
    'YColor', 'k');

legHandles = [hHist h2_5 h97_5 actualLines(:)'];

legEntries = {'Permuted peak lags', ...
    '2.5% permutation control lag', ...
    '97.5% permutation control lag'};

for s = 1:nSess

    if ~isnan(peakLags(s))
        legEntries{end+1} = ...
            sprintf('%s actual peak lag', ...
            animalLabels(s));
    end
end

legend(legHandles, legEntries, ...
    'Location', 'best', ...
    'Box', 'off', ...
    'FontSize', legendFont);

% Export as vector PDF
exportgraphics(fig4, fullfile(saveDir, ...
    'paper_combined_permutation_distribution.pdf'), ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');

%% ============================
%  D020 cross-correlation
% ============================

d020Idx = find(strcmpi(animalLabels, "D020"), 1);

if ~isempty(d020Idx)

    sessD020 = xcorrResults.sessions(d020Idx);

    fig5 = figure('Name', 'D020: M1 lag vs. correlation', 'Color', 'w', 'Position', [100 100 500 650]);

    hold on;

    hOrig = plot(sessD020.lagsSec, sessD020.xc, 'Color', origColor, 'LineWidth', 2);

    hPeak = xline(sessD020.peakLag, '-', 'Color', peakLagColor, 'LineWidth', 1.5);

    hCorr25 = yline(sessD020.corrCI(1), '--', 'Color', corrCIColor, 'LineWidth', 1);

    hCorr97 = yline(sessD020.corrCI(2), '--', 'Color', corrCIColor, 'LineWidth', 1);

    hPerm25 = xline(lagCIAll(d020Idx,1), '--', 'Color', permBoundColor, 'LineWidth', 1.5);

    hPerm97 = xline(lagCIAll(d020Idx,2), '--', 'Color', permBoundColor, 'LineWidth', 1.5);

    xlim(commonCorrXLim);
    ylim(commonCorrYLim);

    xlabel('Lag (seconds)', 'FontSize', labelFont);

    ylabel('Correlation', 'FontSize', labelFont);

    title('D020', 'FontSize', titleFont);

    box off;
    grid off;

    set(gca, 'FontSize', tickFont, ...
        'LineWidth', axesLineWidth, ...
        'TickDir', 'out', ...
        'TickLength', [0.025 0.025], ...
        'XColor', 'k', ...
        'YColor', 'k');

    legend([hOrig hCorr25 hCorr97 hPeak hPerm25 hPerm97], ...
        {'Real cross-correlation', ...
         '2.5% shift control correlation', ...
         '97.5% shift control correlation', ...
         'Actual peak lag', ...
         '2.5% permutation peak-lag bound', ...
         '97.5% permutation peak-lag bound'}, ...
        'Location', 'southoutside', ...
        'Orientation', 'vertical', ...
        'FontSize', legendFont, ...
        'Box', 'off');

    % Export as vector PDF
    exportgraphics(fig5, fullfile(saveDir, ...
        'paper_cross_correlation_D020.pdf'), ...
        'ContentType', 'vector', ...
        'BackgroundColor', 'white');

else

    warning('D020 was not found in animalLabels.');

end


%% ============================
%  all-animal cross-correlation summary
% ============================

fig6 = figure('Name', 'All animals: M1 lag vs. correlation', 'Color', 'w', 'Position', [100 100 650 650]);

hold on;

individualColor = [0.7 0.7 0.7];
meanColor = [0 0 0];

% Find the first valid session for the common lag vector
summaryLags = [];

for s = 1:nSess

    sess = xcorrResults.sessions(s);

    if ~isempty(sess.xc) && ~isempty(sess.lagsSec)

        summaryLags = sess.lagsSec(:);
        break;

    end
end

% One column per animal
allAnimalCorrs = nan(numel(summaryLags), nSess);

hIndividual = gobjects(0,1);

for s = 1:nSess

    sess = xcorrResults.sessions(s);

    if isempty(sess.xc) || isempty(sess.lagsSec)
        continue;
    end

    % Plot individual animal in gray
    hIndividual(end+1,1) = plot(sess.lagsSec, sess.xc, 'Color', individualColor, 'LineWidth', 1.5);

    % Store correlations on the common lag vector
    if isequal(sess.lagsSec(:), summaryLags)

        allAnimalCorrs(:,s) = sess.xc(:);

    else

        % Interpolate only if lag vectors differ
        allAnimalCorrs(:,s) = interp1(sess.lagsSec(:), sess.xc(:), summaryLags, 'linear', NaN);

    end
end

% Calculate equally weighted mean across animals
meanAnimalCorr = mean(allAnimalCorrs, 2, 'omitnan');

% Plot mean cross-correlation in black
hMean = plot(summaryLags, meanAnimalCorr, 'Color', meanColor, 'LineWidth', 2.5);

xlim(commonCorrXLim);
ylim(commonCorrYLim);

xlabel('Lag (seconds)', 'FontSize', labelFont);

ylabel('Correlation', 'FontSize', labelFont);

title('All animals: M1 lag vs. correlation', 'FontSize', titleFont);

box off;
grid off;

set(gca, 'FontSize', tickFont, ...
    'LineWidth', axesLineWidth, ...
    'TickDir', 'out', ...
    'TickLength', [0.025 0.025], ...
    'XColor', 'k', ...
    'YColor', 'k');

if ~isempty(hIndividual)

    legend([hIndividual(1) hMean], ...
        {'Individual animals', ...
         'Mean across animals'}, ...
        'Location', 'southoutside', ...
        'Orientation', 'horizontal', ...
        'FontSize', legendFont, ...
        'Box', 'off');

end

% Export as vector PDF
exportgraphics(fig6, fullfile(saveDir, 'paper_cross_correlation_all_animals_mean.pdf'), 'ContentType', 'vector', 'BackgroundColor', 'white');

end
