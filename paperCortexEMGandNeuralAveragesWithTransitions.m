function paperCortexEMGandNeuralAveragesWithTransitions(dataFile, channelsToUse, doBaselineNorm)
% plots three cortex-only figures (like thesis fig 8 B panels):
%  1) cortex pyramidal/interneuron averages aligned to emg transition events with shifted percentile bounds
%  2) multiple zoomed channel 1 emg transition panels + cortex firing rates so you can choose the best-looking one
%  3) cortex neural activity aligned to emg transitions with mean emg subplot underneath

% inputs
%   datafile: full path to emg_neural_allchannels.mat
%   channelstouse: vector with channel indices to pool for the aligned averages (default = 1:4)
%   doBaselineNorm: logical, per-trial baseline subtract (-500 to -450 ms)
%                   after avg across neurons but before avg across trials
%                   (default = true)

    if nargin < 2
        channelsToUse = 1:4;
    end
    if nargin < 3 || isempty(doBaselineNorm)
        doBaselineNorm = true;
    end

    % ---- paper formatting and automatic exports ----
    fontSize = 10;
    axesLineWidth = 0.5;
    tickLength = [0.025 0.025];
    saveDir = "X:\David\AnalysesData\InterneuronAnalyses\AA Paper Plots\emg detected transitions and neural activity aligned to emg transition";
    if ~isfolder(saveDir), mkdir(saveDir); end
    animalMatch = regexp(char(dataFile), 'D\d+', 'match', 'once');
    if isempty(animalMatch), animalMatch = 'Animal'; end
    % Avoid overwriting existing plots on repeated runs.
    runTag = datestr(now,'yyyymmdd_HHMMSSFFF');

    % add shadederrorbar if available
    sep = 'c:\github\interneuron-analysis';
    fcn = fullfile(sep,'shadedErrorBar.m');
    if exist(fcn,'file')
        addpath(genpath(sep));
    end

    % infer base directory from the saved data file
    baseDir = fileparts(dataFile);

    % load aligned emg / neural window data and transition indices
    S = load(dataFile, ...
        'emgWindowsCell', ...
        'pyrCxWinCell', ...
        'intCxWinCell', ...
        'tAxis', ...
        'pyrCxWinShiftedCell', ...
        'intCxWinShiftedCell', ...
        'pyrCxWinShiftedMeanCell', ...
        'intCxWinShiftedMeanCell', ...
        'validTransitionsCell');

    % ---------------- helper funcs ----------------
    meanEvt = @(M) squeeze(mean(M, 2, 'omitnan'));
    grandMS = @(E) deal(mean(E, 1, 'omitnan'), std(E, 0, 1, 'omitnan') ./ sqrt(size(E,1)));

    function Eout = subtractTrialBaseline(Ein, tAxisLocal, tStart, tEnd)
        [~, iStart] = min(abs(tAxisLocal - tStart));
        [~, iEnd]   = min(abs(tAxisLocal - tEnd));
        if iEnd < iStart
            tmp = iStart;
            iStart = iEnd;
            iEnd = tmp;
        end
        baselines = mean(Ein(:, iStart:iEnd), 2, 'omitnan');
        Eout = Ein - baselines;
    end

    % ---------------- 1. pool requested channels for the averaged figures ----------------
    emgPool = [];
    pyrCxPool = [];
    intCxPool = [];

    for ch = channelsToUse
        emgChunk = squeeze(S.emgWindowsCell{ch}(:, ch, :));
        emgPool = cat(1, emgPool, emgChunk);

        pyrCxPool = cat(1, pyrCxPool, S.pyrCxWinCell{ch});
        intCxPool = cat(1, intCxPool, S.intCxWinCell{ch});
    end

    % ---------------- 2. gather shifted cortex controls ----------------
    pyrCx_shiftMat = [];
    intCx_shiftMat = [];

    for ch = channelsToUse
        firstPyrCx_evt = meanEvt(S.pyrCxWinShiftedCell{ch});
        firstIntCx_evt = meanEvt(S.intCxWinShiftedCell{ch});

        if doBaselineNorm
            firstPyrCx_evt = subtractTrialBaseline(firstPyrCx_evt, S.tAxis, -500, -450);
            firstIntCx_evt = subtractTrialBaseline(firstIntCx_evt, S.tAxis, -500, -450);
        end

        firstPyrCx = mean(firstPyrCx_evt, 1, 'omitnan');
        firstIntCx = mean(firstIntCx_evt, 1, 'omitnan');

        pyrCxShifts = cell(size(S.pyrCxWinShiftedMeanCell, 2), 1);
        intCxShifts = cell(size(S.intCxWinShiftedMeanCell, 2), 1);

        for k = 1:size(S.pyrCxWinShiftedMeanCell, 2)
            E = S.pyrCxWinShiftedMeanCell{ch, k};
            if doBaselineNorm
                E = subtractTrialBaseline(E, S.tAxis, -500, -450);
            end
            pyrCxShifts{k} = mean(E, 1, 'omitnan');
        end

        for k = 1:size(S.intCxWinShiftedMeanCell, 2)
            E = S.intCxWinShiftedMeanCell{ch, k};
            if doBaselineNorm
                E = subtractTrialBaseline(E, S.tAxis, -500, -450);
            end
            intCxShifts{k} = mean(E, 1, 'omitnan');
        end

        pyrCxShifts = vertcat(pyrCxShifts{:});
        intCxShifts = vertcat(intCxShifts{:});

        pyrCxAll = [firstPyrCx; pyrCxShifts];
        intCxAll = [firstIntCx; intCxShifts];

        pyrCx_shiftMat = cat(1, pyrCx_shiftMat, pyrCxAll);
        intCx_shiftMat = cat(1, intCx_shiftMat, intCxAll);
    end

    pyrCx_pct = prctile(pyrCx_shiftMat, [2.5 97.5], 1);
    intCx_pct = prctile(intCx_shiftMat, [2.5 97.5], 1);

    % ---------------- 3. compute mean & sem for emg ----------------
    mEMG = mean(emgPool, 1, 'omitnan');
    seEMG = std(emgPool, 0, 1, 'omitnan') ./ sqrt(size(emgPool,1));

    % ---------------- 4. compute cortex neural mean ± sem ----------------
    pyrCx_evt = meanEvt(pyrCxPool);
    intCx_evt = meanEvt(intCxPool);

    if doBaselineNorm
        pyrCx_evt = subtractTrialBaseline(pyrCx_evt, S.tAxis, -500, -450);
        intCx_evt = subtractTrialBaseline(intCx_evt, S.tAxis, -500, -450);
    end

    [mPyrCx, sePyrCx] = grandMS(pyrCx_evt);
    [mIntCx, seIntCx] = grandMS(intCx_evt);

    % ---------------- 5. figure 1 ----------------
    figure('Name','Cortex Neural Activity Aligned to EMG Transition Events','Color','w');
    hold on;

    yyaxis left
    hPyr = shadedErrorBar(S.tAxis, mPyrCx, sePyrCx, 'lineProps', {'b', 'LineWidth', 1.5});
    hPyrLo = plot(S.tAxis, pyrCx_pct(1,:), 'b--', 'LineWidth', 1.0);
    hPyrHi = plot(S.tAxis, pyrCx_pct(2,:), 'b--', 'LineWidth', 1.0);
    ylabel('Pyramidal Firing Rate', 'FontSize', fontSize);

    yyaxis right
    hInt = shadedErrorBar(S.tAxis, mIntCx, seIntCx, 'lineProps', {'r', 'LineWidth', 1.5});
    hIntLo = plot(S.tAxis, intCx_pct(1,:), 'r--', 'LineWidth', 1.0);
    hIntHi = plot(S.tAxis, intCx_pct(2,:), 'r--', 'LineWidth', 1.0);
    ylabel('Interneuron Firing Rate', 'FontSize', fontSize);

    xlabel('Time Relative to EMG Transition (ms)', 'FontSize', fontSize);

    ax1 = gca;
    ax1.FontSize = fontSize;
    ax1.LineWidth = axesLineWidth;
    ax1.TickDir = 'out';
    box off;

    yyaxis left
    ax1.YAxis(1).Exponent = 0;
    yyaxis right
    ax1.YAxis(2).Exponent = 0;

    t1 = title('Cortex Neural Activity Aligned to EMG Transition Events', 'FontSize', fontSize);
    t1.Units = 'normalized';
    t1.Position(2) = 0.98;

    legend([hPyr.mainLine, hPyrLo, hInt.mainLine, hIntLo], ...
        {'Pyramidal Mean \pm SEM', ...
         'Pyramidal Shifted 95% Bounds', ...
         'Interneuron Mean \pm SEM', ...
         'Interneuron Shifted 95% Bounds'}, ...
        'Location', 'best');

    savePaperFigure(gcf,'cortex_neural_aligned_to_emg_transitions');

    % ---------------- figure 1 NEW: without SEM shading ----------------

    fig1NoShade = copyobj(gcf,groot);

    set(fig1NoShade, ...
        'Name','Cortex Neural Activity Aligned to EMG Transition Events NEW No Shading', ...
        'Visible','on');

    removeSEMShading(fig1NoShade);

    savePaperFigure(fig1NoShade, 'cortex_neural_aligned_to_emg_transitions_NEW_no_shading');

    % ---------------- 6. load full-session emg and cortex firing rates ----------------
    E = load(fullfile(baseDir, 'EMG1ms.mat'));
    if isfield(E, 'downsampEMG')
        emgAll = E.downsampEMG;
    elseif isfield(E, 'EMG')
        emgAll = E.EMG;
    else
        error('could not find emg variable in EMG1ms.mat');
    end

    if isvector(emgAll)
        emgAll = emgAll(:)';
    end

    F = load(fullfile(baseDir, 'NeuralFiringRates1msBins10msGauss.mat'), 'cortexFRs', 'cortexInds');
    cortexFRs = F.cortexFRs;
    cortexInds = F.cortexInds(:);

    conslidatedDataFoler = 'X:\David\AnalysesData';
    C = load(fullfile(conslidatedDataFoler, 'AA_classifications.mat'), 'classifications');
    classifications = C.classifications;

    animalFolders = {
        'X:\David\ArenaRecordings\D026-032923-ArenaRecording\ProcessedData', ...
        'Z:\David\ArenaRecordings\NeuropixelsTest\D020-062922-ArenaRecording\ProcessedData', ...
        'Z:\David\ArenaRecordings\NeuropixelsTest\D024-111022-ArenaRecording\ProcessedData', ...
        'X:\David\ArenaRecordings\D043-020425-ArenaRecording\ProcessedData'
    };

    matchRow = find(contains(string(animalFolders), string(baseDir)), 1);
    if isempty(matchRow)
        error('could not match baseDir to animalFolders for AA_classifications');
    end

    cortexLabelsAll = classifications{matchRow, 1};
    regionClass = cortexLabelsAll(cortexInds);

    intFRs = cortexFRs(regionClass == 1, :);
    pyrFRs = cortexFRs(regionClass == 0, :);

    meanIntFull = mean(intFRs, 1, 'omitnan');
    meanPyrFull = mean(pyrFRs, 1, 'omitnan');

    % ---------------- 7. figure 2: multiple candidate windows ----------------
    selectedChannel = 1;

    if selectedChannel > size(emgAll,1)
        error('channel 1 does not exist in EMG data.');
    end

    signalCh1 = emgAll(selectedChannel, :);

    if selectedChannel <= numel(S.validTransitionsCell) && ~isempty(S.validTransitionsCell{selectedChannel})
        transitionsCh1 = S.validTransitionsCell{selectedChannel}(:);
        transitionsCh1 = transitionsCh1(~isnan(transitionsCh1));
        transitionsCh1 = transitionsCh1(transitionsCh1 >= 1 & transitionsCh1 <= numel(signalCh1));
        transitionsCh1 = sort(unique(transitionsCh1));
    else
        error('no valid transitions found for channel 1.');
    end

    if isempty(transitionsCh1)
        error('no detected transitions available for channel 1.');
    end

    % avoid windows centered near the biggest emg spike
    [~, biggestSpikeIdx] = max(signalCh1);
    farEnough = abs(transitionsCh1 - biggestSpikeIdx) > 2000;
    candidateTransitions = transitionsCh1(farEnough);

    if isempty(candidateTransitions)
        candidateTransitions = transitionsCh1;
    end

    % choose several examples spread across the remaining candidate transitions
    nExamples = min(6, numel(candidateTransitions));
    exampleIdx = round(linspace(1, numel(candidateTransitions), nExamples));
    exampleTransitions = candidateTransitions(exampleIdx);

    halfWidth = 300; % ms on each side

    for ex = 1:numel(exampleTransitions)
        centerTransition = exampleTransitions(ex);

        xWin = [centerTransition - halfWidth, centerTransition + halfWidth];
        xWin(1) = max(1, xWin(1));
        xWin(2) = min(numel(signalCh1), xWin(2));

        inWin = transitionsCh1 >= xWin(1) & transitionsCh1 <= xWin(2);
        theseTransitions = transitionsCh1(inWin);

        figure('Name', sprintf('Channel 1 EMG Transitions Example %d', ex), 'Color', 'w');
        tiledlayout(2, 1, 'TileSpacing', 'tight', 'Padding', 'compact');

        % top subplot
        nexttile;
        hold on;
        hEmg = plot(1:numel(signalCh1), signalCh1, 'k');

        if ~isempty(theseTransitions)
            hTrans = plot(theseTransitions, signalCh1(theseTransitions), 'r*', ...
                'MarkerSize', 8, 'LineWidth', 1.2);
            legend([hEmg hTrans], {'EMG Signal', 'Detected Transition'}, 'Location', 'best');
        else
            legend(hEmg, {'EMG Signal'}, 'Location', 'best');
        end

        title(sprintf('Channel 1 EMG Detected Transitions Example %d', ex), 'FontSize', fontSize);
        xlabel('Time (ms)', 'FontSize', fontSize);
        ylabel('EMG Amplitude', 'FontSize', fontSize);
        xlim(xWin);
        box off;

        ax2 = gca;
        ax2.FontSize = fontSize;
        ax2.LineWidth = axesLineWidth;
        ax2.TickDir = 'out';

        % bottom subplot
        nexttile;
        hold on;
        plot(1:numel(meanPyrFull), meanPyrFull, 'b', 'LineWidth', 1.5);
        plot(1:numel(meanIntFull), meanIntFull, 'r', 'LineWidth', 1.5);

        for iT = 1:numel(theseTransitions)
            xline(theseTransitions(iT), ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.75);
        end

        xlabel('Time (ms)', 'FontSize', fontSize);
        ylabel('Mean Firing Rate', 'FontSize', fontSize);
        title(sprintf('M1 Firing Rates Corresponding to Example %d', ex), 'FontSize', fontSize);
        legend({'Pyramidal Neuron','Interneuron'}, 'Location', 'best');
        xlim(xWin);
        box off;

        ax3 = gca;
        ax3.FontSize = fontSize;
        ax3.LineWidth = axesLineWidth;
        ax3.TickDir = 'out';
        savePaperFigure(gcf,sprintf('EMG_ch1_neural_example_%02d',ex));
    end

    % ---------------- 8. figure 3 ----------------
    figure('Name','M1 Neural Activity with EMG Subplot','Color','w');
    tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    axNeural = nexttile;
    hold on;

    yyaxis left
    hPyr2 = shadedErrorBar(S.tAxis, mPyrCx, sePyrCx, 'lineProps', {'b', 'LineWidth', 1.5});
    hPyrLo2 = plot(S.tAxis, pyrCx_pct(1,:), 'b--', 'LineWidth', 1.0);
    hPyrHi2 = plot(S.tAxis, pyrCx_pct(2,:), 'b--', 'LineWidth', 1.0);
    ylabel('Pyramidal Neuron Firing Rate (spikes/s)','FontSize',fontSize)

    yyaxis right
    hInt2 = shadedErrorBar(S.tAxis, mIntCx, seIntCx, 'lineProps', {'r', 'LineWidth', 1.5});
    hIntLo2 = plot(S.tAxis, intCx_pct(1,:), 'r--', 'LineWidth', 1.0);
    hIntHi2 = plot(S.tAxis, intCx_pct(2,:), 'r--', 'LineWidth', 1.0);
    ylabel('Interneuron Firing Rate (spikes/s)','FontSize',fontSize)

    xline(0,'k:','LineWidth',1)
    title('M1 Neural Activity During EMG Transition Windows','FontSize',fontSize)

    axNeural.FontSize = fontSize;
    axNeural.LineWidth = axesLineWidth;
    axNeural.TickDir = 'out';
    box off

    yyaxis left
    axNeural.YAxis(1).Exponent = 0;
    yyaxis right
    axNeural.YAxis(2).Exponent = 0;

    lgd = legend(axNeural, ...
        [hPyr2.mainLine hPyrLo2 hInt2.mainLine hIntLo2], ...
        {'Pyramidal Mean ± SEM', ...
         'Pyramidal Shifted 95% Bounds', ...
         'Interneuron Mean ± SEM', ...
         'Interneuron Shifted 95% Bounds'}, ...
        'Location','southoutside', ...
        'Orientation','horizontal');

    lgd.FontSize = fontSize;
    lgd.Box = 'off';

    axEMG = nexttile;
    hold on;

    shadedErrorBar(S.tAxis, mEMG, seEMG, 'lineProps', {'k','LineWidth',1.5});
    xline(0,'k:','LineWidth',1)

    xlabel('Time Relative to EMG Transition (ms)','FontSize',fontSize)
    ylabel('EMG Amplitude','FontSize',fontSize)
    title('Mean EMG Aligned to Transition Events','FontSize',fontSize)

    axEMG.FontSize = fontSize;
    axEMG.LineWidth = axesLineWidth;
    axEMG.TickDir = 'out';
    box off
    savePaperFigure(gcf,'cortex_neural_and_mean_emg_aligned');

    % ---------------- figure 3 NEW: without SEM shading ----------------

    fig3NoShade = copyobj(gcf,groot);

    set(fig3NoShade, 'Name','M1 Neural Activity with EMG Subplot NEW No Shading', 'Visible','on');

    removeSEMShading(fig3NoShade);

    savePaperFigure(fig3NoShade, 'cortex_neural_and_mean_emg_aligned_NEW_no_shading');
    
    fprintf('All paper-formatted plots saved in: %s\n',saveDir);

    % ---- shared paper axes style and automatic vector + editable exports ----
    function savePaperFigure(figHandle, suffix)
        axs = findall(figHandle,'Type','axes');
        for ia = 1:numel(axs)
            set(axs(ia),'FontSize',fontSize,'LineWidth',axesLineWidth, ...
                'TickDir','out','TickLength',tickLength, ...
                'XColor','k','Color','w');
            % For yyaxis plots, preserve both y-axis colors (blue/red).
            if numel(axs(ia).YAxis) == 1
                set(axs(ia),'YColor','k');
            end
            grid(axs(ia),'off'); box(axs(ia),'off');
        end
        stem = sprintf('%s_%s_%s',animalMatch,suffix,runTag);
        exportgraphics(figHandle,fullfile(saveDir,[stem '.pdf']), ...
            'ContentType','vector','BackgroundColor','white');
        savefig(figHandle,fullfile(saveDir,[stem '.fig']));
        fprintf('Saved %s\n',fullfile(saveDir,[stem '.pdf']));
    end

    function removeSEMShading(figHandle)

    axs = findall(figHandle,'Type','axes');

    for ia = 1:numel(axs)

        % Preserve original axis limits.
        originalXLim = axs(ia).XLim;

        for iy = 1:numel(axs(ia).YAxis)
            axs(ia).YAxis(iy).LimitsMode = 'manual';
        end

        % Remove shaded SEM patches.
        patches = findall(axs(ia),'Type','patch');
        delete(patches);

        % Remove shadedErrorBar boundary lines.
        edgeLines = findall(axs(ia), ...
            'Type','line','Tag','shadedErrorBar_edge');

        delete(edgeLines);

        axs(ia).XLim = originalXLim;

    end

    % Update legends to reflect removal of SEM shading.
    legends = findall(figHandle,'Type','legend');

    for il = 1:numel(legends)

        labels = string(legends(il).String);

        labels = erase(labels," ± SEM");
        labels = erase(labels," \pm SEM");

        legends(il).String = cellstr(labels);

    end

end
end
