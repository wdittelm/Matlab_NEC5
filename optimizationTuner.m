classdef optimizationTuner < handle
    % optimizationTuner  Genetic algorithm that tunes the element lengths of a
    % fan dipole (or any antenna built from thin-wire elements) so that each band
    % resonates on its target frequency, using the NEC-5 runs of an nec5Handler.
    
    properties
        PopulationSize (1,1) double = 24
        Generations    (1,1) double = 30
        EliteCount     (1,1) double = 2
        TournamentSize (1,1) double = 3
        CrossoverAlpha (1,1) double = 0.3
        MutationRate   (1,1) double = 0.3
        MutationSigma  (1,1) double = 0.25     % fraction of the allowed range
        MaxChangeFrac  (1,1) double = 0.12     % each gene may change a band's length by +/- this fraction
        LengthPenalty  (1,1) double = 0.5
        Patience       (1,1) double = 8        % stop after this many generations without improvement
        MinImprovement (1,1) double = 1e-4     % smallest drop in the best cost that counts as improvement
        ScanSeed       (1,1) logical = true    % first scan each band's length alone to find its dip
        ScanStep       (1,1) double = 0.01     % scan resolution as a fraction of length (1%)
        TargetSwr      (1,1) double = 1.3      % stop early when every band is at or below this SWR
        WorstBandWeight (1,1) double = 0.5     % extra weight on the worst band, so no band is sacrificed
        TuneBands      (1,:) string = string.empty   % empty = tune every band found
        IncludeUntuned (1,1) logical = false   % false: only the tuned bands count in the cost, progress and stop rule
        TuneSpacing    (1,1) logical = false   % true: the gaps between bands along the bus bar are tuned too
        MinGapInches   (1,1) double = 3        % smallest allowed gap
        MaxGapInches   (1,1) double = 8        % largest allowed gap
        MaxSpanInches  (1,1) double = 32       % longest allowed distance from the first to the last wire
        Weights        (1,:) double = []       % per band, in band order; empty = equal
        OffsetsMHz     (1,:) double = 0        % frequencies evaluated around each target, e.g. [-0.02 0 0.02]
        FastGround     (1,1) logical = false   % true: GN 0 during the search, full ground for the final check
        UseParallel    (1,1) logical = true
        KeepFiles      (1,1) logical = false
        VerifySweep    (1,:) double = [6.5 30 0.05]   % [start stop step] MHz for the final sweep; [] skips it
        AutoSweepRange (1,1) logical = true    % true: the sweep covers 0.9 x lowest to 1.1 x highest target, using the step above
        RandomSeed     double = []
        OutputFolder   (1,1) string = ""
        ProgressFcn    = []                    % optional function handle, called after every generation; return true to stop
    end

    properties (SetAccess = private)
        Handler
        Targets
        Bands
        BaseGeometry table
        Best struct = struct()
        Baseline struct = struct()
        History table = table()
        Tuned (1,:) double = []
        Ladder struct = struct()
    end

    properties (Access = private)
        usePool (1,1) logical = false
        origGround (1,1) double = 2
    end

    methods
        function obj = optimizationTuner(handler)
            arguments
                handler (1,1) nec5Handler
            end
            obj.Handler = handler;
            if isempty(handler.Geometry) || isempty(handler.RunConfig)
                handler.loadSpreadsheet();
            end
            obj.BaseGeometry = handler.Geometry;
            obj.Targets = optimizationTuner.defaultTargets();
            obj.parseBands();
        end

        function run(obj)
            if ~isempty(obj.RandomSeed), rng(obj.RandomSeed); end

            tuned = obj.tunedIndexes();
            obj.Tuned = tuned;
            nL = numel(tuned);
            nS = 0;
            if obj.TuneSpacing
                obj.prepareLadder();
                nS = numel(obj.Bands) - 1;
            end
            nG = nL + nS;
            nB = numel(obj.Bands);
            P = obj.PopulationSize;
            F = obj.MaxChangeFrac;
            E = min(obj.EliteCount, P - 1);

            obj.ensureOutputFolder();

            obj.setupPool();
            obj.origGround = obj.Handler.GroundCardType;
            restore = onCleanup(@() obj.restoreGround()); %#ok<NASGU>
            if obj.FastGround
                obj.Handler.GroundCardType = 0;
            end

            pop = obj.initialPopulation(tuned, F);
            costs = nan(P, 1);
            bandSwr = nan(P, nB);
            bestCost = inf;
            stall = 0;
            histRows = [];
            t0 = tic;

            fprintf("Tuning %d band length(s)", nL);
            if nS > 0, fprintf(" and %d gap(s)", nS); end
            fprintf(", population %d, up to %d generations\n", P, obj.Generations);

            for gen = 1:obj.Generations
                need = find(isnan(costs));
                [c, s] = obj.evaluate(pop(need, :), tuned, gen);
                costs(need) = c;
                bandSwr(need, :) = s;

                [costs, order] = sort(costs);
                pop = pop(order, :);
                bandSwr = bandSwr(order, :);

                if bestCost - costs(1) > obj.MinImprovement, stall = 0; else, stall = stall + 1; end
                bestCost = min(bestCost, costs(1));
                histRows(end+1, :) = [gen, costs(1), mean(costs)]; %#ok<AGROW>

                mask = obj.costMask(tuned);
                swrIn = bandSwr(1, mask);
                labIn = string({obj.Bands(mask).label});
                [worst, jw] = max(swrIn);
                fprintf("Gen %2d  best cost %.4f  (mean SWR %.2f, worst %s m at %.2f)  [%.0f s]\n", ...
                    gen, costs(1), exp(mean(log(swrIn))), labIn(jw), worst, toc(t0));

                if ~obj.KeepFiles
                    obj.removeFolder(fullfile(obj.OutputFolder, sprintf("gen_%02d", gen)));
                end
                save(fullfile(obj.OutputFolder, "checkpoint.mat"), "pop", "costs", "bandSwr", "gen");

                if ~isempty(obj.ProgressFcn)
                    info = struct("generation", gen, "maxGenerations", obj.Generations, ...
                        "bestCost", costs(1), "bandSwr", swrIn, ...
                        "bands", labIn, "elapsed", toc(t0));
                    if obj.ProgressFcn(info)
                        fprintf("Stopped by request after generation %d.\n", gen);
                        break
                    end
                end

                if max(swrIn) <= obj.TargetSwr || stall >= obj.Patience || gen == obj.Generations
                    break
                end

                pop = obj.nextGeneration(pop, costs, gen, F);
                costs = [costs(1:E); nan(P - E, 1)];
                bandSwr = [bandSwr(1:E, :); nan(P - E, nB)];
            end

            obj.History = array2table(histRows, "VariableNames", ...
                ["generation", "bestCost", "meanCost"]);

            obj.restoreGround();
            bestFrac = pop(1, :);
            [cv, sv] = obj.evaluate([zeros(1, nG); bestFrac], tuned, 0);
            if ~obj.KeepFiles
                obj.removeFolder(fullfile(obj.OutputFolder, "gen_00"));
            end

            obj.Baseline = struct("cost", cv(1), "bandSwr", sv(1, :));
            gapsIn = [];
            gapsNomIn = [];
            if obj.TuneSpacing
                gapsIn = obj.gapsMeters(bestFrac(nL + 1:end)) / 0.0254;
                gapsNomIn = mean(obj.Ladder.gap, 2).' / 0.0254;
            end
            obj.Best = struct( ...
                "fractions", bestFrac, ...
                "deltaMeters", bestFrac(1:nL) .* [obj.Bands(tuned).meanLength], ...
                "gapsInches", gapsIn, ...
                "gapsNominalInches", gapsNomIn, ...
                "gapLabels", obj.gapLabels(), ...
                "geometry", obj.buildGeometry(bestFrac, tuned), ...
                "cost", cv(2), ...
                "bandSwr", sv(2, :), ...
                "searchCost", costs(1));

            obj.report();
            obj.exportResults();

            if ~isempty(obj.VerifySweep)
                vs = obj.VerifySweep;
                if obj.AutoSweepRange
                    ts = zeros(1, numel(obj.Bands));
                    for j = 1:numel(obj.Bands)
                        ts(j) = obj.Targets(char(obj.Bands(j).label));
                    end
                    vs(1) = floor(0.9 * min(ts) * 10) / 10;
                    vs(2) = ceil(1.1 * max(ts) * 10) / 10;
                end
                obj.Handler.applyGeometry(obj.Best.geometry);
                obj.Handler.startNewRun("tuned");
                obj.Handler.sweepSwr(vs(1), vs(2), vs(3));
            end
        end

        function selfTest(obj)
            % Checks the tuner before a real run: band detection, multi-frequency
            % decks, that a length change moves the SWR, and timing.
            tuned = obj.tunedIndexes();
            nG = numel(tuned);
            obj.ensureOutputFolder();
            G0 = obj.BaseGeometry;
            names = optimizationTuner.nameColumn(G0);

            fprintf("\nBands found (tuned bands marked *)\n");
            fprintf("%6s %9s %6s %12s   %s\n", "Band", "Target", "Legs", "Mean length", "Wires");
            for j = 1:numel(obj.Bands)
                b = obj.Bands(j);
                mark = " ";
                if ismember(j, tuned), mark = "*"; end
                fprintf("%5sm%s %8.3f %6d %10.3f m   %s\n", b.label, mark, ...
                    obj.Targets(char(b.label)), numel(b.rows), b.meanLength, strjoin(names(b.rows), ", "));
            end

            [freqs, bandIdx] = obj.evalFreqs();
            fprintf("\nEvaluation frequencies (MHz): %s\n\n", strjoin(string(freqs.'), ", "));

            t0 = tic;
            swrAll = obj.swrAt(G0, freqs, "multi");
            tMulti = toc(t0);
            ok1 = ~any(isnan(swrAll));
            fprintf("1) One deck with %d frequencies: %s  (%.1f s)\n", numel(freqs), optimizationTuner.pf(ok1), tMulti);
            if ~ok1
                fprintf("   NEC did not return %d impedance blocks. Open %s\n", numel(freqs), ...
                    fullfile(obj.OutputFolder, "selftest", "multi", "eval.out"));
                return
            end

            single = nan(size(freqs));
            for k = 1:numel(freqs)
                single(k) = obj.swrAt(G0, freqs(k), sprintf("single_%d", k));
            end
            diffMax = max(abs(single - swrAll) ./ swrAll);
            fprintf("2) Multi-frequency deck matches single-frequency runs (max difference %.2g%%): %s\n", ...
                100 * diffMax, optimizationTuner.pf(diffMax < 0.01));

            fr = zeros(1, nG);
            fr(1) = 0.02;
            swrC = obj.swrAt(obj.buildGeometry(fr, tuned), freqs, "plus2pct");
            rows = bandIdx == tuned(1);
            changed = max(abs(swrC(rows) - swrAll(rows)) ./ swrAll(rows));
            fprintf("3) Lengthening the %s m wires by 2%% changes their SWR by %.0f%%: %s\n", ...
                obj.Bands(tuned(1)).label, 100 * changed, optimizationTuner.pf(changed > 0.01));

            nW = 1;
            obj.setupPool();
            if obj.usePool
                p = gcp("nocreate");
                if ~isempty(p), nW = p.NumWorkers; end
            end
            fprintf("4) One evaluation takes %.1f s; with %d worker(s) and a population of %d, about %.0f s per generation\n", ...
                tMulti, nW, obj.PopulationSize, ceil(obj.PopulationSize / nW) * tMulti);

            fprintf("\nBaseline SWR at each target (current geometry)\n");
            fprintf("%6s %10s %8s\n", "Band", "Target", "SWR");
            for j = 1:numel(obj.Bands)
                fprintf("%5sm %9.3f %8.2f\n", obj.Bands(j).label, ...
                    obj.Targets(char(obj.Bands(j).label)), max(swrAll(bandIdx == j)));
            end
            fprintf("\nFiles from this test are in %s\n\n", fullfile(obj.OutputFolder, "selftest"));
        end

        function report(obj)
            if isempty(fieldnames(obj.Best))
                error("Run the tuner first.");
            end
            tuned = obj.Tuned;
            fprintf("\nSWR at each band's target frequency (full ground)\n");
            fprintf("%6s %10s %10s %10s\n", "Band", "Target", "Before", "After");
            for j = 1:numel(obj.Bands)
                lab = obj.Bands(j).label;
                fprintf("%5sm %9.3f %10.2f %10.2f\n", lab, obj.Targets(char(lab)), ...
                    obj.Baseline.bandSwr(j), obj.Best.bandSwr(j));
            end

            fprintf("\nCut list (length change per leg, measured along each wire)\n");
            fprintf("%-14s %10s %10s %10s %8s\n", "Wire", "Old (m)", "New (m)", "Change (cm)", "Change");
            G = obj.BaseGeometry;
            names = optimizationTuner.nameColumn(G);
            for k = 1:numel(tuned)
                b = obj.Bands(tuned(k));
                for r = b.rows(:).'
                    L0 = hypot(hypot(G.X2(r) - G.X1(r), G.Y2(r) - G.Y1(r)), G.Z2(r) - G.Z1(r));
                    d = obj.Best.deltaMeters(k);
                    fprintf("%-14s %10.3f %10.3f %+10.1f %+7.1f%%\n", names(r), L0, L0 + d, d * 100, 100 * d / L0);
                end
            end

            if obj.TuneSpacing && ~isempty(obj.Best.gapsInches)
                fprintf("\nGaps between bands along the bus bar\n");
                fprintf("%-10s %9s %9s %9s %14s\n", "Gap", "Old (in)", "New (in)", "Change", "Slot position");
                pos = 0;
                fprintf("%-10s %9s %9s %9s %12.2f in\n", "first wire", "", "", "", pos);
                for i = 1:numel(obj.Best.gapsInches)
                    pos = pos + obj.Best.gapsInches(i);
                    fprintf("%-10s %9.2f %9.2f %+9.2f %12.2f in\n", obj.Best.gapLabels(i), ...
                        obj.Best.gapsNominalInches(i), obj.Best.gapsInches(i), ...
                        obj.Best.gapsInches(i) - obj.Best.gapsNominalInches(i), pos);
                end
                fprintf("Span: %.2f in (limit %.1f in). Slot positions are measured from the first wire.\n", ...
                    sum(obj.Best.gapsInches), obj.MaxSpanInches);
            end
            fprintf("\n");
        end

        function exportResults(obj)
            if isempty(fieldnames(obj.Best)), return, end

            G = obj.Best.geometry;
            for nm = ["X1","Y1","Z1","X2","Y2","Z2","Diameter"]
                if ismember(nm, string(G.Properties.VariableNames))
                    G = renamevars(G, char(nm), char(nm + "(m)"));
                end
            end
            writetable(G, fullfile(obj.OutputFolder, "tuned_geometry.csv"));

            T = obj.cutTable();
            writetable(T, fullfile(obj.OutputFolder, "cut_list.csv"));
            writetable(obj.History, fullfile(obj.OutputFolder, "history.csv"));
            if obj.TuneSpacing && ~isempty(obj.Best.gapsInches)
                gapT = table(obj.Best.gapLabels(:), obj.Best.gapsNominalInches(:), obj.Best.gapsInches(:), ...
                    cumsum(obj.Best.gapsInches(:)), 'VariableNames', ...
                    {'Gap', 'OldInches', 'NewInches', 'SlotPositionInches'});
                writetable(gapT, fullfile(obj.OutputFolder, "gaps.csv"));
            end

            results = struct("best", obj.Best, "baseline", obj.Baseline, ...
                "history", obj.History, "bands", obj.Bands);
            save(fullfile(obj.OutputFolder, "tuner_results.mat"), "results");
            fprintf("Tuner files saved in %s\n", obj.OutputFolder);
        end

        function plotHistory(obj)
            if isempty(obj.History), error("Run the tuner first."); end
            figure("Name", "Tuner convergence", "Color", "w");
            plot(obj.History.generation, obj.History.bestCost, "-o", "LineWidth", 1.5)
            hold on
            plot(obj.History.generation, obj.History.meanCost, "--", "LineWidth", 1)
            grid on
            xlabel("Generation")
            ylabel("Cost (mean log SWR + penalty)")
            legend("Best", "Population mean")
        end

        function labs = gapLabels(obj)
            labs = strings(1, 0);
            if isempty(fieldnames(obj.Ladder)), return, end
            lad = obj.Ladder;
            labs = strings(1, numel(lad.bands) - 1);
            for i = 1:numel(labs)
                labs(i) = lad.bands(lad.ord(i)) + "-" + lad.bands(lad.ord(i + 1)) + " m";
            end
        end

        function T = cutTable(obj)
            G = obj.BaseGeometry;
            names = optimizationTuner.nameColumn(G);
            rows = [];
            wire = strings(0, 1);
            oldL = [];
            newL = [];
            for k = 1:numel(obj.Tuned)
                b = obj.Bands(obj.Tuned(k));
                for r = b.rows(:).'
                    L0 = hypot(hypot(G.X2(r) - G.X1(r), G.Y2(r) - G.Y1(r)), G.Z2(r) - G.Z1(r));
                    rows(end+1, 1) = r; %#ok<AGROW>
                    wire(end+1, 1) = names(r); %#ok<AGROW>
                    oldL(end+1, 1) = L0; %#ok<AGROW>
                    newL(end+1, 1) = L0 + obj.Best.deltaMeters(k); %#ok<AGROW>
                end
            end
            T = table(rows, wire, oldL, newL, 100 * (newL - oldL), ...
                'VariableNames', {'SheetRow', 'Wire', 'OldLength_m', 'NewLength_m', 'Change_cm'});
        end
    end

    methods (Static)
        function targets = defaultTargets()
            % FT8 calling frequencies, MHz, keyed by band in meters
            targets = containers.Map( ...
                {'160','80','60','40','30','20','17','15','12','10','6','2'}, ...
                [1.840 3.573 5.357 7.074 10.136 14.074 18.100 21.074 24.915 28.074 50.313 144.174]);
        end

        function f = ft8MHz(label)
            % Default target frequency for a band label such as "20", or NaN if unknown
            T = optimizationTuner.defaultTargets();
            f = NaN;
            if isKey(T, char(string(label)))
                f = T(char(string(label)));
            end
        end

        function labs = bandLabels(handler)
            % Band labels found in the Geometry sheet's Name column (40M_R, 20M_L, ...),
            % longest wavelength first. Loads the sheet if needed.
            arguments
                handler (1,1) nec5Handler
            end
            if isempty(handler.Geometry) || isempty(handler.RunConfig)
                handler.loadSpreadsheet();
            end
            names = strtrim(optimizationTuner.nameColumn(handler.Geometry));
            labs = strings(0, 1);
            for k = 1:numel(names)
                tok = regexp(char(names(k)), '^(\d+)[mM](?:_[A-Za-z0-9]+)?$', 'tokens', 'once');
                if ~isempty(tok), labs(end+1, 1) = string(tok{1}); end %#ok<AGROW>
            end
            labs = unique(labs, "stable");
            [~, order] = sort(str2double(labs), "descend");
            labs = labs(order);
        end

        function compare(tuners, labels)
            % Compares finished tuners, e.g. one per wire spacing.
            %   optimizationTuner.compare([t6 t8], ["6 in" "8 in"])
            fprintf("\n%-10s %10s", "Setup", "Cost");
            bands = tuners(1).Bands;
            for j = 1:numel(bands)
                fprintf(" %7sm", bands(j).label);
            end
            fprintf("\n");
            for k = 1:numel(tuners)
                fprintf("%-10s %10.4f", labels(k), tuners(k).Best.cost);
                fprintf(" %8.2f", tuners(k).Best.bandSwr);
                fprintf("\n");
            end
            fprintf("(SWR at each band's target frequency after tuning)\n\n");
        end
    end

    methods (Static, Hidden)
        function v = firstValue(col)
            if iscell(col), col = col{1}; else, col = col(1); end
            v = str2double(string(col));
        end

        function s = pf(ok)
            if ok, s = "PASS"; else, s = "FAIL"; end
        end

        function n = nameColumn(G)
            n = string(G.Name);
            n(ismissing(n)) = "";
        end

        function z = safeRun(necExe, inFile, outFile)
            try
                z = nec5Handler.runSweepChunk(necExe, inFile, outFile);
            catch
                z = [];
            end
        end
    end

    methods (Access = private)
        function parseBands(obj)
            G = obj.BaseGeometry;
            if ~ismember("Name", string(G.Properties.VariableNames))
                error("The Geometry sheet needs a Name column with element names like 40M_R and 40M_L.");
            end
            names = strtrim(optimizationTuner.nameColumn(G));
            label = strings(height(G), 1);
            for k = 1:numel(names)
                tok = regexp(char(names(k)), '^(\d+)[mM](?:_[A-Za-z0-9]+)?$', 'tokens', 'once');
                if ~isempty(tok), label(k) = string(tok{1}); end
            end
            labs = unique(label(label ~= ""), "stable");
            if isempty(labs)
                error("No element names like 40M_R or 40M_1 found in the Name column.");
            end

            obj.applyTargetOverrides(labs);

            bands = struct("label", {}, "rows", {}, "meanLength", {});
            for j = 1:numel(labs)
                if ~isKey(obj.Targets, char(labs(j)))
                    error(["No target frequency known for the %s m band. Add a column such as " ...
                        "Target%sM (MHz) to the Run sheet, or set t.Targets(""%s"") = <MHz>."], ...
                        labs(j), labs(j), labs(j));
                end
                rows = find(label == labs(j));
                L = hypot(hypot(G.X2(rows) - G.X1(rows), G.Y2(rows) - G.Y1(rows)), G.Z2(rows) - G.Z1(rows));
                bands(j) = struct("label", labs(j), "rows", rows, "meanLength", mean(L));
            end
            obj.Bands = bands;
        end

        function applyTargetOverrides(obj, labs)
            % A Run sheet column such as Target20M (MHz), Target_20m or Target20 sets that
            % band's target frequency, for bands or frequencies not in the default table.
            R = obj.Handler.RunConfig;
            names = string(R.Properties.VariableNames);
            key = lower(regexprep(names, '[^A-Za-z0-9]', ''));
            for j = 1:numel(labs)
                pat = "^target" + labs(j) + "(m|mhz|mmhz)?$";
                i = find(~cellfun(@isempty, regexp(cellstr(key), char(pat), 'once')), 1);
                if isempty(i), continue, end
                v = optimizationTuner.firstValue(R.(char(names(i))));
                if isfinite(v) && v > 0
                    obj.Targets(char(labs(j))) = v;
                end
            end
        end

        function n = spacingGenes(obj)
            if obj.TuneSpacing, n = numel(obj.Bands) - 1; else, n = 0; end
        end

        function prepareLadder(obj)
            lad = spacingStudy.parseLadder(obj.BaseGeometry);
            if ~isequal(string({obj.Bands.label}).', string(lad.bands(:)))
                error("The bands found by the tuner and by the ladder parser do not match.");
            end
            obj.Ladder = lad;
            nGap = numel(obj.Bands) - 1;
            span = sum(mean(lad.gap, 2)) / 0.0254;
            if span > obj.MaxSpanInches
                error("The current geometry already spans %.1f in, over MaxSpanInches (%.1f).", span, obj.MaxSpanInches);
            end
            if nGap * obj.MinGapInches > obj.MaxSpanInches
                error("%d gaps of at least %.1f in cannot fit in %.1f in.", nGap, obj.MinGapInches, obj.MaxSpanInches);
            end
        end

        function gm = gapsMeters(obj, genes)
       
            F = obj.MaxChangeFrac;
            nominal = mean(obj.Ladder.gap, 2).';
            lo = min(obj.MinGapInches * 0.0254, nominal);
            hi = max(obj.MaxGapInches * 0.0254, nominal);
            gm = nominal;
            for i = 1:numel(nominal)
                g = genes(i) / F;
                if g >= 0
                    gm(i) = nominal(i) + g * (hi(i) - nominal(i));
                else
                    gm(i) = nominal(i) + g * (nominal(i) - lo(i));
                end
            end
            maxSpan = obj.MaxSpanInches * 0.0254;
            if sum(gm) > maxSpan
                room = gm - lo;
                if sum(room) > 0
                    gm = gm - (sum(gm) - maxSpan) * room / sum(room);
                end
            end
        end

        function mask = costMask(obj, tuned)
            nB = numel(obj.Bands);
            if obj.IncludeUntuned
                mask = true(1, nB);
            else
                mask = ismember(1:nB, tuned);
            end
        end

        function tuned = tunedIndexes(obj)
            labs = string({obj.Bands.label});
            if isempty(obj.TuneBands)
                tuned = 1:numel(obj.Bands);
            else
                tuned = find(ismember(labs, obj.TuneBands));
                if isempty(tuned)
                    error("None of TuneBands (%s) match the bands found (%s).", ...
                        strjoin(obj.TuneBands, ", "), strjoin(labs, ", "));
                end
            end
        end

        function ensureOutputFolder(obj)
            if obj.OutputFolder == ""
                obj.OutputFolder = fullfile(obj.Handler.WorkDir, ...
                    "tuner_" + string(datetime("now", Format="yyyyMMdd_HHmmss")));
            end
            if ~isfolder(obj.OutputFolder), mkdir(obj.OutputFolder); end
        end

        function swr = swrAt(obj, G, freqs, tag)
            d = fullfile(obj.OutputFolder, "selftest", tag);
            if ~isfolder(d), mkdir(d); end
            inFile = fullfile(d, "eval.nec");
            outFile = fullfile(d, "eval.out");
            obj.Handler.writeFreqListDeck(inFile, G, freqs);
            z = optimizationTuner.safeRun(obj.Handler.NecExe, inFile, outFile);
            if isempty(z) || size(z, 1) ~= numel(freqs)
                swr = nan(numel(freqs), 1);
                return
            end
            Z = complex(z(:, 2), z(:, 3));
            z0 = obj.Handler.Z0Ohms;
            gam = min(abs((Z - z0) ./ (Z + z0)), 0.9999);
            swr = (1 + gam) ./ (1 - gam);
        end

        function setupPool(obj)
            obj.usePool = false;
            if obj.UseParallel && license("test", "Distrib_Computing_Toolbox") && ~isempty(which("gcp"))
                try
                    obj.Handler.startPool();
                    obj.usePool = true;
                catch err
                    warning("Parallel pool unavailable (%s). Running serially.", err.message);
                end
            end
        end

        function restoreGround(obj)
            obj.Handler.GroundCardType = obj.origGround;
        end

        function removeFolder(~, folder)
            try
                if isfolder(folder), rmdir(folder, "s"); end
            catch
            end
        end

        function G = buildGeometry(obj, fracs, tuned)
            G = obj.BaseGeometry;
            nL = numel(tuned);
            if numel(fracs) > nL
                G = spacingStudy.applyGaps(G, obj.Ladder, obj.gapsMeters(fracs(nL + 1:end)));
            end
            for j = 1:nL
                b = obj.Bands(tuned(j));
                d = fracs(j) * b.meanLength;
                for r = b.rows(:).'
                    p1 = [G.X1(r) G.Y1(r) G.Z1(r)];
                    p2 = [G.X2(r) G.Y2(r) G.Z2(r)];
                    L0 = norm(p2 - p1);
                    pn = p1 + (p2 - p1) / L0 * (L0 + d);
                    G.X2(r) = pn(1);
                    G.Y2(r) = pn(2);
                    G.Z2(r) = pn(3);
                end
            end
        end

        function [freqs, bandIdx] = evalFreqs(obj)
            freqs = [];
            bandIdx = [];
            for j = 1:numel(obj.Bands)
                f = obj.Targets(char(obj.Bands(j).label)) + obj.OffsetsMHz(:);
                freqs = [freqs; f]; %#ok<AGROW>
                bandIdx = [bandIdx; j * ones(numel(f), 1)]; %#ok<AGROW>
            end
        end

        function [cost, bandSwr] = evaluate(obj, pop, tuned, gen)
            nP = size(pop, 1);
            nB = numel(obj.Bands);
            [freqs, bandIdx] = obj.evalFreqs();

            genDir = fullfile(obj.OutputFolder, sprintf("gen_%02d", gen));
            inFiles = strings(nP, 1);
            outFiles = strings(nP, 1);
            for i = 1:nP
                d = fullfile(genDir, sprintf("ind_%02d", i));
                if ~isfolder(d), mkdir(d); end
                inFiles(i) = fullfile(d, "eval.nec");
                outFiles(i) = fullfile(d, "eval.out");
                obj.Handler.writeFreqListDeck(inFiles(i), obj.buildGeometry(pop(i, :), tuned), freqs);
            end

            necExe = obj.Handler.NecExe;
            z = cell(nP, 1);
            if obj.usePool && nP > 1
                parfor i = 1:nP
                    z{i} = optimizationTuner.safeRun(necExe, inFiles(i), outFiles(i));
                end
            else
                for i = 1:nP
                    z{i} = optimizationTuner.safeRun(necExe, inFiles(i), outFiles(i));
                end
            end

            z0 = obj.Handler.Z0Ohms;
            bandSwr = nan(nP, nB);
            for i = 1:nP
                if isempty(z{i}) || size(z{i}, 1) ~= numel(freqs)
                    bandSwr(i, :) = 100;
                    continue
                end
                Z = complex(z{i}(:, 2), z{i}(:, 3));
                gam = min(abs((Z - z0) ./ (Z + z0)), 0.9999);
                swr = (1 + gam) ./ (1 - gam);
                for j = 1:nB
                    bandSwr(i, j) = max(swr(bandIdx == j));
                end
            end

            w = obj.Weights;
            if isempty(w), w = ones(1, nB); end
            if numel(w) ~= nB
                error("Weights needs %d values, one per band (%s).", nB, strjoin(string({obj.Bands.label}), ", "));
            end
            mask = obj.costMask(tuned);
            w(~mask) = 0;
            lg = log(bandSwr);
            cost = (lg * w(:)) / sum(w) + obj.WorstBandWeight * max(lg(:, mask), [], 2) ...
                + obj.LengthPenalty * sum(pop(:, 1:numel(tuned)) .^ 2, 2);
        end

        function pop = initialPopulation(obj, tuned, F)
            P = obj.PopulationSize;
            nS = obj.spacingGenes();
            nG = numel(tuned) + nS;
            pop = zeros(P, nG);
            k = 2;
            centre = zeros(1, nG);

            if obj.ScanSeed
                sc = [obj.scanSeed(tuned, F), zeros(1, nS)];
                pop(k, :) = sc;
                centre = sc;
                k = k + 1;
            end

            seed = obj.seedFromSweep(tuned, F);
            if ~isempty(seed) && k <= P
                pop(k, :) = [seed, zeros(1, nS)];
                k = k + 1;
            end

            nLeft = max(P - k + 1, 0);
            nWide = floor(nLeft / 4);
            nNear = nLeft - nWide;
            if nWide > 0
                pop(k:k + nWide - 1, :) = (2 * rand(nWide, nG) - 1) * F;
            end
            if nNear > 0
                pop(k + nWide:P, :) = min(max(centre + randn(nNear, nG) * F / 6, -F), F);
            end
        end

        function best = scanSeed(obj, tuned, F)
            % Changes one band's length at a time over the whole range and keeps the
            % length that puts that band's dip closest to its target frequency.
            nG = numel(tuned);
            fr = -F:obj.ScanStep:F;
            nS = numel(fr);
            scan = zeros(nG * nS, nG);
            for j = 1:nG
                scan((j - 1) * nS + (1:nS), j) = fr(:);
            end
            fprintf("Scanning each band's length alone (%d runs)...\n", size(scan, 1));
            [~, bandSwr] = obj.evaluate(scan, tuned, 0);

            best = zeros(1, nG);
            for j = 1:nG
                rows = (j - 1) * nS + (1:nS);
                [m, i] = min(bandSwr(rows, tuned(j)));
                if m <= 3
                    best(j) = fr(i);
                end
            end
            if ~obj.KeepFiles
                obj.removeFolder(fullfile(obj.OutputFolder, "gen_00"));
            end
            labs = string({obj.Bands(tuned).label});
            parts = strings(1, nG);
            for j = 1:nG
                parts(j) = sprintf("%s m %+.1f%%", labs(j), 100 * best(j));
            end
            fprintf("Scan result: %s\n", strjoin(parts, ", "));
        end

        function seed = seedFromSweep(obj, tuned, F)
            seed = [];
            S = obj.Handler.SwrData;
            if isempty(S), return, end
            seed = zeros(1, numel(tuned));
            for j = 1:numel(tuned)
                t = obj.Targets(char(obj.Bands(tuned(j)).label));
                w = abs(S.frequencyMHz - t) <= 0.15 * t;
                if ~any(w), continue, end
                f = S.frequencyMHz(w);
                v = S.swr(w);
                [~, i] = min(v);
                seed(j) = min(max(f(i) / t - 1, -F), F);
            end
        end

        function newPop = nextGeneration(obj, pop, costs, gen, F)
            P = size(pop, 1);
            nG = size(pop, 2);
            E = min(obj.EliteCount, P - 1);
            newPop = zeros(P, nG);
            newPop(1:E, :) = pop(1:E, :);
            sigma = obj.MutationSigma * F * (1 - 0.7 * gen / obj.Generations);
            a = obj.CrossoverAlpha;
            for i = E + 1:P
                p1 = obj.tournament(pop, costs);
                p2 = obj.tournament(pop, costs);
                child = p1 + (rand(1, nG) * (1 + 2 * a) - a) .* (p2 - p1);
                mut = rand(1, nG) < obj.MutationRate;
                child = child + mut .* sigma .* randn(1, nG);
                newPop(i, :) = min(max(child, -F), F);
            end
        end

        function p = tournament(obj, pop, costs)
            idx = randi(size(pop, 1), obj.TournamentSize, 1);
            [~, k] = min(costs(idx));
            p = pop(idx(k), :);
        end
    end
end