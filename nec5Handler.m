classdef nec5Handler < handle
    % nec5Handler  Spreadsheet-driven NECv5 workflow.
    %
 

    properties
        SpreadsheetFile (1,1) string                 % local .xlsx path or Google Sheets URL
        NecExe          (1,1) string = ""            % path to NECv5 executable 
        WorkDir         (1,1) string = string(tempdir)   % parent folder; each run gets a subfolder
        RunName         (1,1) string = ""            % subfolder name 
        StartMHz        (1,1) double = NaN           % NaN 
        StopMHz         (1,1) double = NaN           % reserved for the SWR sweep
        PatternThetaPoints (1,1) double = 91         % RP card: theta points (0..180 deg)
        PatternPhiPoints   (1,1) double = 180        % RP card: phi points   (0..358 deg)
        PatternStepDeg     (1,1) double = 2          % RP card: theta/phi increment
        Z0Ohms             (1,1) double = 50         % reference impedance for SWR
        UseParallel        (1,1) logical = true      % sweepSwr: split frequencies across workers
        SweepWorkers       (1,1) double = 0          % sweepSwr pool size; 0 = use the open pool / MATLAB default
        SwrYLim            (1,2) double = [1 10]     % fixed SWR axis range on the SWR plot
        SaveImages         (1,1) logical = true      % false skips the PNG exports and the .fig files
        PatternDynamicRangeDb (1,1) double = 40      % color range of the 3-D wireframe (dB below peak)
        CopperSigma        (1,1) double = 5.8e7      % S/m
        AluminumSigma      (1,1) double = 3.77e7     % S/m
        InsulationRefMHz   (1,1) double = 14         % frequency used for the insulation velocity factor
        GeometrySheet      (1,1) string = "Geometry" % tab holding the wire geometry
        RunSheet           (1,1) string = "Run"      % tab holding the run settings
        GroundCardType     (1,1) double = 2          % 2 = Sommerfeld, 0 = faster reflection-coefficient ground
    end

    properties (Access = private)
        GroundCfg   struct = struct()                % cached ground/soil settings from the Run sheet
    end

    properties (SetAccess = private)
        Geometry    table = table()
        RunConfig   table = table()
        RunFolder   (1,1) string = ""
        InputFile   (1,1) string = ""
        OutputFile  (1,1) string = ""
        OutputLines (:,1) string = strings(0,1)
        FarField    table = table()
        SwrData     table = table()
        WireCurrents table = table()
        Results     struct = struct()
    end

    methods
        %% ---------------------------------------------------------- ctor
        function obj = nec5Handler(spreadsheetFile, necExe, workDir, startMhz, stopMhz)
            arguments
                spreadsheetFile (1,1) string
                necExe          (1,1) string = ""
                workDir         (1,1) string = string(tempdir)
                startMhz        (1,1) double = NaN
                stopMhz         (1,1) double = NaN
            end
            obj.SpreadsheetFile = spreadsheetFile;
            obj.NecExe          = necExe;
            obj.WorkDir         = workDir;
            obj.StartMHz        = startMhz;
            obj.StopMHz         = stopMhz;
        end

        %% ------------------------------------------------- full pipeline
        function results = run(obj)
            obj.RunFolder = "";          % force a fresh folder for every run
            obj.WireCurrents = table();
            obj.prepareRunFolder();
            obj.loadSpreadsheet();
            obj.writeNecDeck();
            obj.runNec();
            obj.readOutput();
            obj.parseFarField();
            obj.buildResults();
            obj.plotResults();
            obj.saveOutputs();
            results = obj.Results;
        end

        %% ------------------------------------------------ spreadsheet IO
        function loadSpreadsheet(obj)
            % Geometry headers may carry units
            % Columns are converted to meters here, so NEC always sees meters.
            % A header with no unit is assumed to already be in meters.
            obj.GroundCfg = struct();
            t0 = tic;
            [geo, obj.RunConfig, how] = nec5Handler.readSheets(obj.SpreadsheetFile, obj.GeometrySheet, obj.RunSheet);
            obj.Geometry = nec5Handler.normalizeGeometryUnits(geo);
            fprintf("Spreadsheet (%s) loaded in %.2f s\n", how, toc(t0));

            nec5Handler.mustHaveVars(obj.Geometry, ...
                ["X1","Y1","Z1","X2","Y2","Z2","Diameter","Segments"]);
            nec5Handler.mustHaveVars(obj.RunConfig, ["FeedWire","FeedSegment"]);
            obj.resolveFeed();          % needs a FeedCurrent or FeedVoltage column
            wp = obj.wireProperties();
            nMat = nnz(wp.sigma > 0);
            nIns = nnz(wp.dLperM > 0);
            fprintf("Wire loading: %d wires with finite conductivity, %d wires with insulation\n", nMat, nIns);
            if nMat == 0 && nIns == 0
                warning("No Material or insulation columns found in the loaded Geometry table, so no LD cards will be written. Columns found: %s", ...
                    strjoin(string(obj.Geometry.Properties.VariableNames), ", "));
            end
        end

        function updateSpreadsheet(obj)
            nec5Handler.updateSpreadsheetCache(obj.SpreadsheetFile, obj.GeometrySheet, obj.RunSheet);
            obj.Geometry = table();
            obj.RunConfig = table();
            obj.GroundCfg = struct();
        end

        function writeFreqListDeck(obj, inputFile, geometry, freqsMHz)
            runCfg = obj.RunConfig;
            fid = fopen(inputFile, 'w');
            if fid < 0
                error("Could not open %s for writing.", inputFile);
            end
            c = onCleanup(@() fclose(fid)); %#ok<NASGU>

            fprintf(fid, "CM Optimizer evaluation\n");
            fprintf(fid, "CE\n");
            for k = 1:height(geometry)
                r = geometry(k,:);
                fprintf(fid, "GW %d %d %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n", ...
                    k, r.Segments, r.X1, r.Y1, r.Z1, r.X2, r.Y2, r.Z2, r.Diameter / 2);
            end
            fprintf(fid, "GE 0\n");

            g = obj.resolveGround();
            switch g.type
                case "real"
                    fprintf(fid, "GN %d 0 0 0 %.6g %.6g\n", obj.GroundCardType, g.epsr, g.sigma);
                case "perfect"
                    fprintf(fid, "GN 1 0 0 0 0.0 0.0\n");
                otherwise
            end
            obj.writeWireLoads(fid);

            [feedMode, feedVal] = obj.resolveFeed();
            exType = 0;
            if feedMode == "current", exType = 4; end
            fprintf(fid, "EX %d %d %d 0 %.9g 0.0\n", exType, ...
                runCfg.FeedWire(1), runCfg.FeedSegment(1), feedVal);

            for f = freqsMHz(:).'
                fprintf(fid, "FR 0 1 0 0 %.6f 0.000000\n", f);
                fprintf(fid, "XQ 0\n");
            end
            fprintf(fid, "EN\n");
        end

        function applyGeometry(obj, geometry)
            obj.Geometry = geometry;
        end

        function setGround(obj, sigma, epsr)
            % Overrides the soil from the Run sheet (real ground) until the sheet is
            % loaded again. sigma in S/m, epsr = relative dielectric constant.
            if isempty(obj.RunConfig)
                obj.loadSpreadsheet();
            end
            g = obj.resolveGround();
            g.type = "real";
            g.sigma = sigma;
            g.epsr = epsr;
            obj.GroundCfg = g;
        end

        function pool = startPool(obj)
            pool = obj.ensurePool();
        end

        function startNewRun(obj, name)
            obj.RunName = string(name);
            obj.RunFolder = "";
            obj.prepareRunFolder();
        end

        %% -------------------------------------------- .nec file creator
        function inputFile = writeNecDeck(obj, inputFile)
            % Writes the NEC input instructions from Geometry and RunConfig.
            arguments
                obj
                inputFile (1,1) string = ""
            end

            if isempty(obj.Geometry) || isempty(obj.RunConfig)
                obj.loadSpreadsheet();
            end
            obj.prepareRunFolder();

            if strlength(inputFile) == 0
                inputFile = fullfile(obj.RunFolder, "model.nec");
            end
            obj.InputFile = inputFile;

            [freqMHz, stepMHz] = obj.resolveFrequency();
            obj.writeDeck(inputFile, freqMHz, stepMHz, 1, true);
        end

        %% ---------------------------------------------------- NEC engine
        function runNec(obj)
            if obj.InputFile == ""
                error("No input file yet. Call writeNecDeck first.");
            end
            obj.OutputFile = fullfile(obj.RunFolder, "nec.out");

            if strlength(obj.NecExe) > 0
                cmd = nec5Handler.necCommand(obj.NecExe, obj.InputFile, obj.OutputFile);
                disp("Calling NECv5 Engine..");
                [status, cmdout] = system(cmd);
                if status ~= 0
                    error("NECv5 failed:\n%s", cmdout);
                end
            else
                warning("Skipping NEC run because NecExe is empty.");
            end
        end

        function readOutput(obj)
            if ~isfile(obj.OutputFile)
                error("NECv5 output file was not created: %s", obj.OutputFile);
            end
            obj.OutputLines = readlines(obj.OutputFile);
            nec5Handler.detectNecOutputErrors(obj.OutputLines, obj.OutputFile);

            if any(contains(obj.OutputLines, "WAVELENGTH=") & contains(obj.OutputLines, "NaN"))
                error(["NEC ran at an invalid frequency (wavelength = NaN), so all results are NaN. " ...
                    "Check StartMHz on the Run sheet. Deck: %s"], obj.InputFile);
            end
        end

        %% -------------------------------------------------- far field
        function ff = parseFarField(obj)
            % Parses the NEC-5 "RADIATION PATTERNS" table:
          
            lines = obj.OutputLines;
            u = upper(lines);

            headerIdx = find(contains(u, "THETA") & contains(u, "PHI") & ...
                             contains(u, "VERT") & contains(u, "TOTAL"), 1, "first");
            if isempty(headerIdx)
                error("Could not locate the radiation pattern table in the NEC .out file.");
            end

            data = nec5Handler.parseNumericSection(lines, headerIdx + 1, 5);
            if isempty(data)
                error("Radiation pattern table was found but contained no numeric rows.");
            end

            % Frequency from the "FREQUENCY= x MHZ" line
            freqMHz = NaN;
            fIdx = find(contains(u, "FREQUENCY=") & contains(u, "MHZ"), 1, "first");
            if ~isempty(fIdx)
                freqMHz = nec5Handler.parseFrequencyMHz(lines(fIdx));
            end

            thetaDeg = data(:,1);
            phiDeg   = data(:,2);
            totalDb  = data(:,5);
            totalDb(totalDb < -900) = NaN;     % NEC marks below-ground directions -999.99

            ff = table( ...
                repmat(freqMHz, size(thetaDeg)), ...
                mod(phiDeg + 180, 360) - 180, ...
                90 - thetaDeg, ...
                totalDb, ...
                'VariableNames', ["frequencyMHz","azimuthDeg","elevationDeg","gainDb"]);

            obj.FarField = ff;
        end

        function results = buildResults(obj)
            ff = obj.FarField;
            nec5Handler.mustHaveVars(ff, ...
                ["frequencyMHz","azimuthDeg","elevationDeg","gainDb"]);

            freqMHz = unique(ff.frequencyMHz);
            freqMHz = freqMHz(1);
            ff = ff(ff.frequencyMHz == freqMHz, :);

            azimuthDeg   = unique(ff.azimuthDeg);
            elevationDeg = unique(ff.elevationDeg);

            % Place each row on the grid
            [~, ia] = ismember(ff.azimuthDeg,   azimuthDeg);
            [~, ie] = ismember(ff.elevationDeg, elevationDeg);
            gainDb = nan(numel(elevationDeg), numel(azimuthDeg));
            gainDb(sub2ind(size(gainDb), ie, ia)) = ff.gainDb;

            hasGround = obj.resolveGround().type ~= "free";

            results = struct();
            results.inputs = struct( ...
                "spreadsheetFile", obj.SpreadsheetFile, ...
                "necExe",          obj.NecExe, ...
                "workDir",         obj.WorkDir, ...
                "runFolder",       obj.RunFolder, ...
                "inputFile",       obj.InputFile, ...
                "outputFile",      obj.OutputFile);
            results.geometry  = obj.Geometry;
            results.runConfig = obj.RunConfig;
            results.farFieldGraph = struct( ...
                "title",        "3-D Far-Field Pattern", ...
                "xLabel",       "Azimuth (deg)", ...
                "yLabel",       "Elevation (deg)", ...
                "frequencyMHz", freqMHz, ...
                "azimuthDeg",   azimuthDeg, ...
                "elevationDeg", elevationDeg, ...
                "gainDb",       gainDb, ...
                "gainMaxDb",    max(gainDb(:), [], "omitnan"), ...
                "dynamicRangeDb", obj.PatternDynamicRangeDb, ...
                "hasGround",    hasGround, ...
                "figureHandle", []);

            obj.Results = results;
        end

        %% ------------------------------------------------------ SWR sweep
        function swrData = sweepSwr(obj, startMHz, stopMHz, stepMHz)
            % Frequency sweep of input impedance and SWR.
            
            % The sweep is split into one contiguous block of frequencies per
            % parallel worker. The number of workers depends on the
            % physical number of threads available on the system this is
            % being run on
            arguments
                obj
                startMHz (1,1) double = NaN
                stopMHz  (1,1) double = NaN
                stepMHz  (1,1) double = NaN
            end

            if strlength(obj.NecExe) == 0
                error("sweepSwr needs NecExe to be set.");
            end
            if isempty(obj.Geometry) || isempty(obj.RunConfig)
                obj.loadSpreadsheet();
            end
            obj.prepareRunFolder();

            % ---- resolve sweep limits
            if isnan(startMHz), startMHz = obj.StartMHz; end
            if isnan(stopMHz),  stopMHz  = obj.StopMHz;  end
            if isnan(startMHz) || isnan(stepMHz)
                [sheetStart, sheetStep] = obj.resolveFrequency();
                if isnan(startMHz), startMHz = sheetStart; end
                if isnan(stepMHz),  stepMHz  = sheetStep;  end
            end
            if ~(isfinite(startMHz) && isfinite(stopMHz) && isfinite(stepMHz)) ...
                    || startMHz <= 0 || stepMHz <= 0 || stopMHz < startMHz
                error("Invalid sweep: start=%g, stop=%g, step=%g MHz (need 0 < start <= stop, step > 0).", ...
                    startMHz, stopMHz, stepMHz);
            end

            nFreq = floor((stopMHz - startMHz) / stepMHz + 1e-9) + 1;
            freqs = startMHz + (0:nFreq-1).' * stepMHz;

            % ---- pick the number of chunks (one per worker)
            tStart = tic;
            nWorkers = 1;
            canPar = obj.UseParallel && license("test", "Distrib_Computing_Toolbox");
            if canPar && isempty(which("gcp"))
                warning(["Parallel Computing Toolbox is licensed but not installed " ...
                    "(gcp not found). Install it from Home > Add-Ons. Running serially."]);
                canPar = false;
            end
            if canPar
                try
                    pool = obj.ensurePool();
                    nWorkers = pool.NumWorkers;
                catch err
                    warning("Parallel pool unavailable (%s). Running serially.", err.message);
                    canPar = false;
                end
            end
            nChunks = min(nFreq, nWorkers);
            edges = round(linspace(0, nFreq, nChunks + 1));

            % ---- write one deck per chunk 
            sweepDir = fullfile(obj.RunFolder, "swr");
            inFiles  = strings(nChunks, 1);
            outFiles = strings(nChunks, 1);
            for c = 1:nChunks
                idx = edges(c)+1 : edges(c+1);
                chunkDir = fullfile(sweepDir, sprintf("chunk_%02d", c));
                if ~isfolder(chunkDir), mkdir(chunkDir); end
                inFiles(c)  = fullfile(chunkDir, "sweep.nec");
                outFiles(c) = fullfile(chunkDir, "sweep.out");
                obj.writeDeck(inFiles(c), freqs(idx(1)), stepMHz, numel(idx), false);
            end

            % ---- run the chunks
            necExe = obj.NecExe;
            chunkRes = cell(nChunks, 1);
            if canPar && nChunks > 1
                parfor c = 1:nChunks
                    chunkRes{c} = nec5Handler.runSweepChunk(necExe, inFiles(c), outFiles(c));
                end
            else
                for c = 1:nChunks
                    chunkRes{c} = nec5Handler.runSweepChunk(necExe, inFiles(c), outFiles(c));
                end
            end

            % ---- impedance -> SWR
            z = sortrows(vertcat(chunkRes{:}), 1);        % [freq, R, X]
            Z = complex(z(:,2), z(:,3));
            gamma = abs((Z - obj.Z0Ohms) ./ (Z + obj.Z0Ohms));
            gamma = min(gamma, 1);                        % |gamma| >= 1 -> SWR = Inf
            swr = (1 + gamma) ./ (1 - gamma);

            obj.SwrData = table(z(:,1), z(:,2), z(:,3), swr, 'VariableNames', ...
                {'frequencyMHz','resistanceOhm','reactanceOhm','swr'});
            swrData = [z(:,1), swr];

            writetable(obj.SwrData, fullfile(obj.RunFolder, "swr.csv"));

            obj.Results.swrGraph = struct( ...
                "title",        "SWR vs Frequency", ...
                "xLabel",       "Frequency (MHz)", ...
                "yLabel",       "SWR", ...
                "frequencyMHz", z(:,1), ...
                "swr",          swr, ...
                "figureHandle", []);
            obj.plotSwr();

            fprintf("SWR sweep: %d points, %d chunk(s) on %d worker(s), %.2f s\n", ...
                nFreq, nChunks, nWorkers, toc(tStart));
        end

        function plotSwr(obj)
            if isempty(obj.SwrData)
                error("No SWR data yet. Call sweepSwr first.");
            end

            f = obj.SwrData.frequencyMHz;
            v = obj.SwrData.swr;

            gam = (v - 1) ./ (v + 1);
            gam(~isfinite(v)) = 1;
            gam = min(max(gam, 0), 1);

            fig = figure("Name", "SWR vs Frequency", "Color", "w");
            ax = axes("Parent", fig);
            hold(ax, "on")

            minorSwr = [1.2 1.3 1.4 1.6 1.7 1.8 1.9 2.5 4 6 7 8 9 15 20 30 50];
            for m = (minorSwr - 1) ./ (minorSwr + 1)
                yline(ax, m, ":", "Color", [0.85 0.85 0.85], "HandleVisibility", "off");
            end

            plot(ax, f, gam, "LineWidth", 1.5);

            grid(ax, "on")
            box(ax, "on")
            xlabel(ax, "Frequency (MHz)")
            ylabel(ax, "SWR")
            title(ax, "SWR vs Frequency (Z_0 = " + obj.Z0Ohms + " \Omega)")

            xl = [min(f) max(f)];
            if xl(1) == xl(2)
                xl = xl + [-0.5 0.5];
            end
            xlim(ax, xl)
            ylim(ax, [0 1])

            tickSwr = [1 1.1 1.5 2 3 5 10 Inf];
            tickG = (tickSwr - 1) ./ (tickSwr + 1);
            tickG(isinf(tickSwr)) = 1;
            tickLabels = compose("%g", tickSwr);
            tickLabels(isinf(tickSwr)) = "INF";
            yticks(ax, tickG)
            yticklabels(ax, tickLabels)

            marker = plot(ax, NaN, NaN, "o", "MarkerSize", 9, ...
                "MarkerFaceColor", [0.85 0.2 0.2], "MarkerEdgeColor", "k");
            label = text(ax, 0.02, 0.96, "", "Units", "normalized", ...
                "VerticalAlignment", "top", "BackgroundColor", "w", ...
                "EdgeColor", [0.6 0.6 0.6], "Margin", 4);

            disableDefaultInteractivity(ax);
            ax.Toolbar.Visible = "off";

            fig.UserData = struct("ax", ax, "marker", marker, "label", label, ...
                "f", f, "v", v, "g", gam, ...
                "R", obj.SwrData.resistanceOhm, "X", obj.SwrData.reactanceOhm, ...
                "z0", obj.Z0Ohms, "dragging", false);

            fig.WindowButtonDownFcn   = @(~,~) nec5Handler.swrPress(fig);
            fig.WindowButtonMotionFcn = @(~,~) nec5Handler.swrDrag(fig);
            fig.WindowButtonUpFcn     = @(~,~) nec5Handler.swrRelease(fig);

            nec5Handler.applyLightStyle(fig);

            [~, iBest] = min(v);
            nec5Handler.setSwrTrace(fig, iBest);
            setappdata(fig, "swrIdx", iBest);

            if obj.SaveImages && obj.RunFolder ~= ""
                saveas(fig, fullfile(obj.RunFolder, "swr_plot.png"));
                savefig(fig, fullfile(obj.RunFolder, "swr_plot.fig"));
            end
            if isfield(obj.Results, "swrGraph")
                obj.Results.swrGraph.figureHandle = fig;
            end
        end
        



        %% ----------------------------------------------------- wire currents
        function T = parseWireCurrents(obj)
            % Reads the "Wire Currents" table from the NEC output into
            % obj.WireCurrents (one row per segment, lengths in meters).
            lines = obj.getOutputLines();
            u = upper(lines);

            hdr = find(contains(u, "WIRE CURRENTS"), 1, "first");
            if isempty(hdr)
                error("No wire current table in the NEC output (currents may be turned off).");
            end

            data = nec5Handler.parseNumericSection(lines, hdr + 1, 10);
            if isempty(data)
                error("The wire current table has no numeric rows (NaN output? check the frequency).");
            end

            % NEC prints coordinates and segment length in wavelengths
            inWavelengths = any(contains(u(hdr:min(hdr + 6, numel(u))), "NORMALIZED BY WAVELENGTH"));
            fLine = find(contains(u(1:hdr), "FREQUENCY=") & contains(u(1:hdr), "MHZ"), 1, "last");
            freqMHz = NaN;
            if ~isempty(fLine)
                freqMHz = nec5Handler.parseFrequencyMHz(lines(fLine));
            end
            scale = 1;
            if inWavelengths
                if ~isfinite(freqMHz) || freqMHz <= 0
                    error("Cannot convert wire current lengths to meters: frequency not found in the output.");
                end
                scale = 299.792458 / freqMHz;
            end

            T = table(data(:,1), data(:,2), data(:,3)*scale, data(:,4)*scale, ...
                data(:,5)*scale, data(:,6)*scale, data(:,7), data(:,8), data(:,9), data(:,10), ...
                'VariableNames', {'Segment','Wire','X_m','Y_m','Z_m','SegLength_m', ...
                                  'Real_A','Imag_A','Mag_A','Phase_deg'});
            T.Properties.UserData = struct("frequencyMHz", freqMHz);
            obj.WireCurrents = T;
        end

        function T = printWireCurrents(obj, wires)
            % Prints the current on every segment to the Command Window.
           
            % Also saves wire_currents.csv in the run folder. Returns the rows printed.
            arguments
                obj
                wires (1,:) double = []
            end
            if isempty(obj.WireCurrents)
                obj.parseWireCurrents();
            end
            allT = obj.WireCurrents;
            nm  = obj.wireNames(allT.Wire);

            if obj.RunFolder ~= ""
                out = allT;
                out.Name = nm;
                writetable(out, fullfile(obj.RunFolder, "wire_currents.csv"));
            end

            keep = true(height(allT), 1);
            if ~isempty(wires)
                keep = ismember(allT.Wire, wires);
                if ~any(keep)
                    error("No segments found for wire(s): %s", num2str(wires));
                end
            end
            T = allT(keep, :);
            nm = nm(keep);

            f = allT.Properties.UserData.frequencyMHz;
            fprintf("\nWire currents at %.4f MHz  (%d segments)\n", f, height(T));
            fprintf("%5s %5s  %-18s %9s %9s %9s %9s %12s %12s %12s %9s\n", ...
                "Seg", "Wire", "Name", "X (m)", "Y (m)", "Z (m)", "Len (m)", ...
                "Real (A)", "Imag (A)", "|I| (A)", "Phase");
            for k = 1:height(T)
                fprintf("%5d %5d  %-18.18s %9.3f %9.3f %9.3f %9.4f %12.4e %12.4e %12.4e %9.2f\n", ...
                    T.Segment(k), T.Wire(k), nm(k), T.X_m(k), T.Y_m(k), T.Z_m(k), ...
                    T.SegLength_m(k), T.Real_A(k), T.Imag_A(k), T.Mag_A(k), T.Phase_deg(k));
            end
            fprintf("\n");
        end

        %% ------------------------------------------------- save run outputs
        function saveOutputs(obj)
            % Stores results and plots in the run folder:
            %   results.mat, farfield.csv, farfield_pattern.png / .fig
            if obj.RunFolder == ""
                error("No run folder yet. Call run() first.");
            end

            % Results struct without the figure handle
            results = obj.Results;
            if isfield(results, "farFieldGraph")
                results.farFieldGraph.figureHandle = [];
            end
            save(fullfile(obj.RunFolder, "results.mat"), "results");

            if ~isempty(obj.FarField)
                writetable(obj.FarField, fullfile(obj.RunFolder, "farfield.csv"));
            end

            fig = obj.Results.farFieldGraph.figureHandle;
            if obj.SaveImages && ~isempty(fig) && isgraphics(fig)
                % .fig keeps the tabs and sliders
                savefig(fig, fullfile(obj.RunFolder, "farfield_pattern.fig"));

                % Images are exported per axes
              
                u = fig.UserData;
                try
                    u.tabGroup.SelectedTab = u.tabFF;
                    drawnow
                    nec5Handler.exportAxes(u.ax3d, fullfile(obj.RunFolder, "farfield_3d.png"));
                    mode0 = u.cutPopup.Value;
                    cutFiles = ["farfield_azimuth_cut.png", "farfield_elevation_cut.png"];
                    for m = 1:2                               % export both cuts
                        u.cutPopup.Value = m;
                        nec5Handler.onModeChange(fig);
                        nec5Handler.exportAxes(u.axCut, fullfile(obj.RunFolder, cutFiles(m)));
                    end
                    u.cutPopup.Value = mode0;
                    nec5Handler.onModeChange(fig);
                    u.tabGroup.SelectedTab = u.tabAnt;
                    drawnow
                    nec5Handler.exportAxes(u.axAnt, fullfile(obj.RunFolder, "geometry_3d.png"));
                    u.tabGroup.SelectedTab = u.tabFF;
                catch err
                    warning("Could not export far-field images: %s", err.message);
                end
            end
        end

        %% --------------------------------------------------------- plots
        function plotGeometry(obj, ax)
            % 3-D wireframe of the structure
            
            arguments
                obj
                ax = []
            end
            if isempty(obj.Geometry) || isempty(obj.RunConfig)
                obj.loadSpreadsheet();
            end
            feed = struct("wire", obj.RunConfig.FeedWire(1), ...
                          "segment", obj.RunConfig.FeedSegment(1));
            hasGround = obj.resolveGround().type ~= "free";

            ownFigure = isempty(ax);
            if ownFigure
                fig = figure("Name", "Antenna Geometry", "Color", "w");
                ax = axes("Parent", fig);
            end

            nec5Handler.drawGeometry(ax, obj.Geometry, feed, hasGround);

            if ownFigure
                nec5Handler.applyLightStyle(fig);
                if obj.SaveImages && obj.RunFolder ~= ""
                    nec5Handler.exportAxes(ax, fullfile(obj.RunFolder, "geometry_3d.png"));
                end
            end
        end

        function plotResults(obj)
            feed = struct("wire", obj.RunConfig.FeedWire(1), ...
                          "segment", obj.RunConfig.FeedSegment(1));
            obj.Results.farFieldGraph.figureHandle = ...
                nec5Handler.plotFarField3D(obj.Results.farFieldGraph, obj.Geometry, feed);
        end
    end

    methods (Static)
        function updateSpreadsheetCache(url, geoSheet, runSheet)
            arguments
                url      (1,1) string
                geoSheet (1,1) string = "Geometry"
                runSheet (1,1) string = "Run"
            end
            if ~startsWith(url, "http", IgnoreCase=true)
                disp("The spreadsheet is a local file; nothing to update.");
                return
            end
            t0 = tic;
            nec5Handler.readTab(url, geoSheet, true, true);
            nec5Handler.readTab(url, runSheet, false, true);
            fprintf("Tabs '%s' and '%s' updated in %.2f s\n", geoSheet, runSheet, toc(t0));
        end

        function tf = hasStoredCopy(url, geoSheet, runSheet)
            arguments
                url      (1,1) string
                geoSheet (1,1) string = "Geometry"
                runSheet (1,1) string = "Run"
            end
            if ~startsWith(url, "http", IgnoreCase=true)
                tf = isfile(url);
                return
            end
            tf = isfile(nec5Handler.cacheFile(url, geoSheet)) && isfile(nec5Handler.cacheFile(url, runSheet));
        end
    end

    %% ------------------------------------------------------------ private
    methods (Access = private)
        function wp = wireProperties(obj)
            G = obj.Geometry;
            n = height(G);
            names = string(G.Properties.VariableNames);
            key = lower(regexprep(names, '[^A-Za-z]', ''));

            wp = struct("sigma", zeros(n,1), "dLperM", zeros(n,1), "vf", ones(n,1));

            isEps = contains(key, "dielec") | contains(key, "permit") | contains(key, "epsr");
            isThk = (contains(key, "insul") | contains(key, "coat") | contains(key, "thick")) & ~isEps;
            iMat = find(contains(key, "material") | contains(key, "metal"), 1);
            iThk = find(isThk, 1);
            iEps = find(isEps, 1);

            if ~isempty(iMat)
                mats = string(G.(char(names(iMat))));
                mats(ismissing(mats)) = "";
                for k = 1:n
                    m = lower(strtrim(mats(k)));
                    if m == "" || contains(m, "copper") || m == "cu"
                        wp.sigma(k) = obj.CopperSigma;
                    elseif contains(m, "alum")
                        wp.sigma(k) = obj.AluminumSigma;
                    elseif contains(m, "perfect") || contains(m, "lossless") || contains(m, "none")
                        wp.sigma(k) = 0;
                    else
                        error("Unknown wire material '%s' on wire %d (use Copper, Aluminum or Perfect).", m, k);
                    end
                end
            end

            if ~isempty(iThk) && ~isempty(iEps)
                thk = nec5Handler.numericColumn(G.(char(names(iThk))));
                eps = nec5Handler.numericColumn(G.(char(names(iEps))));
                tok = regexp(char(names(iThk)), '[\(\[]\s*([A-Za-z]+)\s*[\)\]]', 'tokens', 'once');
                if isempty(tok), unit = "mm"; else, unit = string(tok{1}); end
                thk = thk * nec5Handler.unitScale(unit);
                thk(isnan(thk)) = 0;
                eps(isnan(eps)) = 1;

                R0 = 299.792458 / obj.InsulationRefMHz / (2*pi);
                for k = 1:n
                    if thk(k) <= 0 || eps(k) <= 1, continue, end
                    a = G.Diameter(k) / 2;
                    b = a + thk(k);
                    R = max(R0, 10 * b);
                    wp.vf(k) = sqrt((log(b/a)/eps(k) + log(R/b)) / log(R/a));
                    wp.dLperM(k) = 2e-7 * log(R/a) * (1 / wp.vf(k)^2 - 1);
                end
            end
        end

        function writeWireLoads(obj, fid)
            wp = obj.wireProperties();
            for k = 1:numel(wp.sigma)
                if wp.sigma(k) > 0
                    fprintf(fid, "LD 5 %d 0 0 %.6g\n", k, wp.sigma(k));
                end
                if wp.dLperM(k) > 0
                    fprintf(fid, "LD 2 %d 0 0 0 %.6g 0\n", k, wp.dLperM(k));
                end
            end
        end

        function [mode, val] = resolveFeed(obj)
            % The Run sheet gives the source as FeedCurrent (amps) or FeedVoltage
            
            runCfg = obj.RunConfig;
            names = string(runCfg.Properties.VariableNames);
            if ismember("FeedCurrent", names) && isfinite(runCfg.FeedCurrent(1))
                mode = "current";
                val = runCfg.FeedCurrent(1);
            elseif ismember("FeedVoltage", names) && isfinite(runCfg.FeedVoltage(1))
                mode = "voltage";
                val = runCfg.FeedVoltage(1);
            else
                error("The Run sheet needs a FeedCurrent (A) or FeedVoltage (V) column with a number in it.");
            end
            if val == 0
                error("Feed %s on the Run sheet must not be 0.", mode);
            end
        end

        function pool = ensurePool(obj)
            % Process pool of SweepWorkers workers (0 = MATLAB's default size).
          
            want = obj.SweepWorkers;
            pool = gcp('nocreate');
            if ~isempty(pool) && want > 0 && pool.NumWorkers ~= want
                delete(pool);
                pool = [];
            end
            if isempty(pool)
                c = parcluster('Processes');
                if want > 0
                    if c.NumWorkers < want
                        c.NumWorkers = want;         
                    end
                    pool = parpool(c, want);
                else
                    pool = parpool(c);
                end
            end
        end

        function lines = getOutputLines(obj)
            if ~isempty(obj.OutputLines)
                lines = obj.OutputLines;
            elseif obj.OutputFile ~= "" && isfile(obj.OutputFile)
                lines = readlines(obj.OutputFile);
            else
                error("No NEC output yet. Call run() first.");
            end
        end

        function nm = wireNames(obj, wireIdx)
            % Wire names from the Name column of the Geometry sheet, if present.
            nm = strings(size(wireIdx));
            if ~isempty(obj.Geometry) && ismember("Name", string(obj.Geometry.Properties.VariableNames))
                g = string(obj.Geometry.Name);
                ok = wireIdx >= 1 & wireIdx <= numel(g);
                nm(ok) = g(wireIdx(ok));
            end
        end

        function g = resolveGround(obj)
            % Finds soil settings on the Run sheet by column name:
            %   type         a column containing "ground" or "soil"  (Real / Perfect / Free)
            %   conductivity a column containing "conduct" or "sigma" (S/m; header with mS -> mS/m)
            %   dielectric   a column containing "dielec", "permit", "epsr" or "epsilon"
            % With conductivity and dielectric present and no type column, ground is Real.
            if ~isempty(fieldnames(obj.GroundCfg))
                g = obj.GroundCfg;
                return
            end

            runCfg = obj.RunConfig;
            names = string(runCfg.Properties.VariableNames);
            key = lower(regexprep(names, '[^A-Za-z]', ''));

            isCond = contains(key, "conduct") | contains(key, "sigma");
            isEps  = contains(key, "dielec") | contains(key, "permit") | ...
                     contains(key, "epsr") | contains(key, "epsilon");
            isType = (contains(key, "ground") | contains(key, "soil")) & ~isCond & ~isEps;
            iCond = find(isCond, 1);
            iEps  = find(isEps,  1);
            iType = find(isType, 1);

            g = struct("type", "free", "epsr", NaN, "sigma", NaN);

            if isempty(iCond) && isempty(iEps) && isempty(iType)
                warning("No ground/soil settings found on the Run sheet; using free space.");
                obj.GroundCfg = g;
                return
            end

            if isempty(iType)
                g.type = "real";
            else
                t = lower(strtrim(string(nec5Handler.firstCell(runCfg.(char(names(iType)))))));
                if contains(t, "perfect")
                    g.type = "perfect";
                elseif contains(t, "free") || contains(t, "none")
                    g.type = "free";
                elseif contains(t, "real") || contains(t, "finite") || contains(t, "soil")
                    g.type = "real";
                else
                    error("Unrecognized ground type '%s' on the Run sheet (use Real, Perfect or Free space).", t);
                end
            end

            if g.type == "real"
                if isempty(iCond) || isempty(iEps)
                    error("Ground type is Real but the Run sheet needs both a conductivity and a dielectric constant column.");
                end
                g.sigma = str2double(string(nec5Handler.firstCell(runCfg.(char(names(iCond))))));
                g.epsr  = str2double(string(nec5Handler.firstCell(runCfg.(char(names(iEps))))));
                if contains(key(iCond), "ms")            % header like Conductivity(mS/m)
                    g.sigma = g.sigma * 1e-3;
                end
                if ~isfinite(g.sigma) || g.sigma < 0
                    error("Soil conductivity on the Run sheet must be a number >= 0 (S/m), got %g.", g.sigma);
                end
                if ~isfinite(g.epsr) || g.epsr < 1
                    error("Soil dielectric constant on the Run sheet must be a number >= 1, got %g.", g.epsr);
                end
            end

            obj.GroundCfg = g;
        end

        function writeDeck(obj, inputFile, freqMHz, stepMHz, nSteps, withPattern)
            % Writes a NEC deck: geometry, feed, FR sweep of nSteps, optional RP.
            % THESE INSTRUCTIONS
            geometry = obj.Geometry;
            runCfg   = obj.RunConfig;

            fid = fopen(inputFile, 'w');
            if fid < 0
                error("Could not open %s for writing.", inputFile);
            end
            c = onCleanup(@() fclose(fid)); %#ok<NASGU>

            fprintf(fid, "CM Spreadsheet-driven NEC input\n");
            fprintf(fid, "CE\n");

            for k = 1:height(geometry)
                r = geometry(k,:);
                fprintf(fid, "GW %d %d %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n", ...
                    k, r.Segments, r.X1, r.Y1, r.Z1, r.X2, r.Y2, r.Z2, r.Diameter / 2);
            end

            fprintf(fid, "GE 0\n");

            g = obj.resolveGround();
            switch g.type
                case "real"        % Sommerfeld/Norton
                    fprintf(fid, "GN %d 0 0 0 %.6g %.6g\n", obj.GroundCardType, g.epsr, g.sigma);
                case "perfect"
                    fprintf(fid, "GN 1 0 0 0 0.0 0.0\n");
                otherwise          % free space
            end
            obj.writeWireLoads(fid);
            % EX I1 I2 I3 I4 F1 F2
            %   I1 = 0 voltage source, 4 current source
            %   I2 = tag (FeedWire), I3 = segment within that tag (FeedSegment)
            %   I4 = 0: the sign of I3 picks the segment end (negative = end 1, positive = end 2)
            %   F1/F2 = real/imag part of the voltage (V) or current (A)
            [feedMode, feedVal] = obj.resolveFeed();
            exType = 0;
            if feedMode == "current", exType = 4; end
            fprintf(fid, "EX %d %d %d 0 %.9g 0.0\n", exType, ...
                runCfg.FeedWire(1), runCfg.FeedSegment(1), feedVal);
            fprintf(fid, "FR 0 %d 0 0 %.6f %.6f\n", nSteps, freqMHz, stepMHz);
            if withPattern
                fprintf(fid, "RP 0 %d %d 1000 0.0 0.0 %.6f %.6f\n", ...
                    obj.PatternThetaPoints, obj.PatternPhiPoints, ...
                    obj.PatternStepDeg, obj.PatternStepDeg);
            else
                % FR alone only sets up the frequencies. NEC needs an execution
                % card (XQ, RP, ...) to solve and print input parameters.
                fprintf(fid, "XQ 0\n");
            end
            fprintf(fid, "EN\n");
        end

        function prepareRunFolder(obj)
            % Creates <WorkDir>/<RunName> once per run. Never reuses an
            % existing folder: a suffix (_2, _3, ...) is added instead.
            if obj.RunFolder ~= ""
                return
            end
            if ~isfolder(obj.WorkDir)
                mkdir(obj.WorkDir);
            end

            name = obj.RunName;
            if strlength(name) == 0
                name = "run_" + string(datetime("now", Format="yyyyMMdd_HHmmss"));
            end
            name = regexprep(name, '[\\/:*?"<>|]', "_");   % keep it a valid folder name

            folder = fullfile(obj.WorkDir, name);
            k = 2;
            while isfolder(folder)
                folder = fullfile(obj.WorkDir, name + "_" + k);
                k = k + 1;
            end
            mkdir(folder);
            obj.RunFolder = string(folder);
        end

        function [freqMHz, stepMHz] = resolveFrequency(obj)
            runCfg = obj.RunConfig;
            if ~isnan(obj.StartMHz)
                freqMHz = obj.StartMHz;
            elseif ismember("StartMHz", string(runCfg.Properties.VariableNames))
                freqMHz = runCfg.StartMHz(1);
            else
                error("No start frequency: set StartMHz or add a StartMHz column to the Run sheet.");
            end

            if ~isfinite(freqMHz) || freqMHz <= 0
                error(["Start frequency must be a positive number, got %g MHz. " ...
                    "Check the StartMHz column on the Run sheet (blank cells read as NaN)."], freqMHz);
            end

            stepMHz = 0;
            if ismember("StepMHz", string(runCfg.Properties.VariableNames))
                if isfinite(runCfg.StepMHz(1))
                    stepMHz = runCfg.StepMHz(1);
                end
            end
        end
    end

    methods (Static, Hidden)
        function cmd = necCommand(necExe, inFile, outFile)
            % Runs NEC from the folder that holds the deck. With real ground NEC
          
            necExe = nec5Handler.absPath(necExe);        % unchanged if it is just on the PATH
            inFile = nec5Handler.absPath(inFile);
            [outDir, outName, outExt] = fileparts(char(outFile));
            outFile = fullfile(nec5Handler.absPath(outDir), [outName outExt]);
            folder = fileparts(char(inFile));
            if ispc
                cmd = sprintf('cd /d "%s" && "%s" "%s" "%s"', folder, necExe, inFile, outFile);
            else
                cmd = sprintf('cd "%s" && "%s" "%s" "%s"', folder, necExe, inFile, outFile);
            end
        end

        function p = absPath(p)
            if isempty(char(p)), p = pwd; return, end
            [ok, info] = fileattrib(char(p));
            if ok, p = info.Name; end
        end

        function z = runSweepChunk(necExe, inFile, outFile)
            % Runs one NEC sweep chunk and returns [freqMHz, R, X] rows.
            % Static + self-contained so it can run on parallel workers.
            cmd = nec5Handler.necCommand(necExe, inFile, outFile);
            [status, cmdout] = system(cmd);
            if status ~= 0
                error("NECv5 failed for %s:\n%s", inFile, cmdout);
            end
            if ~isfile(outFile)
                error("NECv5 output file was not created: %s", outFile);
            end
            lines = readlines(outFile);
            nec5Handler.detectNecOutputErrors(lines, outFile);
            try
                z = nec5Handler.parseInputImpedance(lines);
            catch err
                error("%s\nSee %s", err.message, outFile);
            end
        end
    end

    methods (Static, Access = private)

        function v = numericColumn(col)
            if isnumeric(col)
                v = double(col(:));
            else
                v = str2double(string(col(:)));
            end
        end
        function [geo, runCfg, how] = readSheets(file, geoSheet, runSheet)
            persistent cache
            file = string(file);

            if startsWith(file, "http", IgnoreCase=true)
                stored = isfile(nec5Handler.cacheFile(file, geoSheet)) && ...
                         isfile(nec5Handler.cacheFile(file, runSheet));
                geo = nec5Handler.readTab(file, geoSheet, true, false);
                runCfg = nec5Handler.readTab(file, runSheet, false, false);
                if stored
                    how = "stored local copy";
                else
                    how = "downloaded and stored locally";
                end
                return
            end

            how = "local file";
            d = dir(char(file));
            if ~isempty(d) && ~isempty(cache) && cache.file == file && cache.date == d(1).datenum ...
                    && cache.geoSheet == geoSheet && cache.runSheet == runSheet
                geo = cache.geo;
                runCfg = cache.runCfg;
                how = "local file, unchanged";
                return
            end

            geo = readtable(file, Sheet=geoSheet, VariableNamingRule="preserve");
            runCfg = readtable(file, Sheet=runSheet);

            if ~isempty(d)
                cache = struct("file", file, "date", d(1).datenum, "geoSheet", geoSheet, ...
                    "runSheet", runSheet, "geo", geo, "runCfg", runCfg);
            end
        end

        function t = readTab(url, sheetName, preserve, refresh)
            f = nec5Handler.cacheFile(url, sheetName);
            if ~refresh && isfile(f)
                S = load(f);
                t = S.t;
                return
            end
            try
                t = nec5Handler.readTabRaw(url, sheetName, preserve);
            catch err
                names = nec5Handler.tabNames(url);
                hit = names(strcmpi(strtrim(names), strtrim(sheetName)));
                if ~isempty(hit)
                    t = nec5Handler.readTabRaw(url, hit(1), preserve);
                elseif isempty(names)
                    error("Could not read tab '%s' (%s). Check the exact tab name.", sheetName, err.message);
                else
                    error("Tab '%s' was not found. Tabs in this spreadsheet: %s", ...
                        sheetName, strjoin(names, ", "));
                end
            end
            save(f, "t");
        end

        function t = readTabRaw(url, sheetName, preserve)
            if preserve
                t = readtable(url, Sheet=sheetName, VariableNamingRule="preserve");
            else
                t = readtable(url, Sheet=sheetName);
            end
        end

        function names = tabNames(url)
            try
                names = string(sheetnames(url));
            catch
                names = strings(0, 1);
            end
            names = names(:);
        end

        function f = cacheFile(url, sheetName)
            folder = fullfile(string(prefdir), "nec5Handler_sheet");
            if ~isfolder(folder), mkdir(folder); end
            tok = regexp(char(url), '/spreadsheets/d/([A-Za-z0-9_-]+)', 'tokens', 'once');
            if isempty(tok), id = "sheet"; else, id = string(tok{1}); end
            tab = string(matlab.lang.makeValidName(char(sheetName)));
            f = fullfile(folder, id + "__" + tab + ".mat");
        end

        function v = firstCell(col)
            if iscell(col), v = col{1}; else, v = col(1); end
        end

        function r = patternRadius(gainDb, gainMax, ~)
            % EZNEC-style compressed dB scale: radius = 10^(dB/40), 1 at the peak.
           
            r = 10 .^ ((gainDb - gainMax) / 40);
            r(isnan(gainDb)) = 0;
        end

        function geo = normalizeGeometryUnits(geo)
            % Scales X1..Z2 and Diameter to meters based on a "(unit)" header
            % suffix and renames those columns to plain X1, ..., Diameter.
            bases = ["X1","Y1","Z1","X2","Y2","Z2","Diameter"];
            names = string(geo.Properties.VariableNames);
            newNames = names;

            for base = bases
                for k = 1:numel(names)
                    nm = strtrim(names(k));
                    if ~startsWith(nm, base, IgnoreCase=true)
                        continue
                    end
                    % whatever follows the name: "", "(mm)", " [mm]", "_mm", ...
                    rest = extractAfter(nm, strlength(base));
                    unit = strtrim(erase(rest, ["(", ")", "[", "]", "_", "-"]));
                    if strlength(unit) == 0
                        unit = "m";                       % no unit given -> meters
                    elseif ~isempty(regexp(char(unit), '[^A-Za-z]', 'once'))
                        continue                          % e.g. X10 is not X1
                    end
                    geo.(char(names(k))) = geo.(char(names(k))) * nec5Handler.unitScale(unit);
                    newNames(k) = base;
                    break
                end
            end
            geo.Properties.VariableNames = cellstr(newNames);
        end

        function scale = unitScale(unit)
            switch lower(string(unit))
                case "m",  scale = 1;
                case "cm", scale = 0.01;
                case "mm", scale = 0.001;
                case "in", scale = 0.0254;
                case "ft", scale = 0.3048;
                otherwise
                    error("Unknown length unit '%s' in a Geometry header (use m, cm, mm, in or ft).", unit);
            end
        end

        function setSwrTrace(fig, i)
            s = fig.UserData;
            s.marker.XData = s.f(i);
            s.marker.YData = s.g(i);

            Z = complex(s.R(i), s.X(i));
            gam = abs((Z - s.z0) / (Z + s.z0));
            if isfinite(s.v(i)), swrTxt = sprintf("%.2f", s.v(i)); else, swrTxt = "Inf"; end
            if gam > 0, rlTxt = sprintf("%.1f dB", -20*log10(gam)); else, rlTxt = "Inf"; end
            if s.X(i) < 0, sgn = "-"; else, sgn = "+"; end

            s.label.String = sprintf( ...
                "%.4f MHz\nSWR %s\nZ = %.1f %s j%.1f ohm\n|Z| = %.1f ohm\nReturn loss %s", ...
                s.f(i), swrTxt, s.R(i), sgn, abs(s.X(i)), abs(Z), rlTxt);
        end

        function swrPress(fig)
            % Start dragging only if the press lands on the trace point.
            s = fig.UserData;
            cp = s.ax.CurrentPoint(1, 1:2);
            xl = s.ax.XLim;
            yl = s.ax.YLim;
            d = hypot((cp(1) - s.marker.XData) / diff(xl), (cp(2) - s.marker.YData) / diff(yl));
            if d <= 0.04
                fig.UserData.dragging = true;
                fig.Pointer = "fleur";
            end
        end

        function swrDrag(fig)
            s = fig.UserData;
            if ~s.dragging, return, end
            x = min(max(s.ax.CurrentPoint(1, 1), s.ax.XLim(1)), s.ax.XLim(2));
            [~, i] = min(abs(s.f - x));                   % snap to nearest sweep point
            if isequal(getappdata(fig, "swrIdx"), i), return, end   % stilll on the same point
            setappdata(fig, "swrIdx", i);
            nec5Handler.setSwrTrace(fig, i);
            drawnow limitrate nocallbacks
        end

        function swrRelease(fig)
            fig.UserData.dragging = false;
            fig.Pointer = "arrow";
        end

        function f = parseFrequencyMHz(line)
            tok = regexp(char(upper(line)), 'FREQUENCY\s*=\s*([-+0-9.ED]+)', 'tokens', 'once');
            if isempty(tok)
                f = NaN;
            else
                f = str2double(strrep(tok{1}, 'D', 'E'));
            end
        end

        function z = parseInputImpedance(lines)
            % One row per frequency: [freqMHz, R, X] 
           
            u = upper(lines);
            hdr = find(contains(u, "ANTENNA INPUT PARAMETERS"));
            if isempty(hdr)
                error("Could not locate the antenna input parameters table in the NEC .out file.");
            end
            fLines = find(contains(u, "FREQUENCY=") & contains(u, "MHZ"));

            z = nan(numel(hdr), 3);
            for k = 1:numel(hdr)
                fi = fLines(find(fLines < hdr(k), 1, "last"));
                if isempty(fi), continue, end
                f = nec5Handler.parseFrequencyMHz(lines(fi));

                for j = hdr(k)+1 : min(hdr(k)+12, numel(lines))
                    v = nec5Handler.parseNumericValues(strtrim(lines(j)));
                    if numel(v) >= 9
                        z(k,:) = [f, v(end-4), v(end-3)];
                        break
                    end
                end
            end

            bad = any(~isfinite(z), 2);
            if any(bad)
                error(["NEC returned no valid input impedance for %d of %d frequencies " ...
                    "(NaN output). Check geometry, feed and frequency."], nnz(bad), size(z,1));
            end
        end

        function mustHaveVars(tbl, vars)
            names = string(tbl.Properties.VariableNames);
            missing = vars(~ismember(vars, names));
            if ~isempty(missing)
                error("Missing spreadsheet columns: %s\nColumns found: %s", ...
                    strjoin(missing, ", "), strjoin(names, ", "));
            end
        end

        function detectNecOutputErrors(lines, outputFile)
            u = upper(strtrim(lines));
            isError = false(size(u));

            for k = 1:numel(u)
                line = u(k);
                if contains(line, "NO ERROR") || contains(line, "0 ERROR")
                    continue;
                end
                isError(k) = ~isempty(regexp(line, ...
                    '\b(ERROR|FATAL|ABORT|UNRECOVERABLE|SEGMENTATION FAULT|INVALID)\b', 'once'));
            end

            badLines = lines(isError & strlength(strtrim(lines)) > 0);
            if ~isempty(badLines)
                error("NECv5 reported errors in %s:\n%s", outputFile, strjoin(badLines, newline));
            end
        end

        function idx = findSectionHeader(lines, keywords)
            u = upper(lines);
            mask = true(size(u));
            for k = 1:numel(keywords)
                mask = mask & contains(u, upper(keywords(k)));
            end
            idx = find(mask, 1, "first");
        end

        function data = parseNumericSection(lines, startIdx, minCols)
            data = zeros(0, minCols);
            rest = strtrim(lines(startIdx:end));

            isData = startsWith(rest, ["0","1","2","3","4","5","6","7","8","9","-","+","."]);
            k0 = find(isData, 1);
            if isempty(k0)
                return
            end

            kBlank = find(strlength(rest(k0:end)) == 0, 1);
            if isempty(kBlank)
                kEnd = numel(rest);
            else
                kEnd = k0 + kBlank - 2;
            end

            num = '([-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?)';
            pat = ['^' num repmat(['\s+' num], 1, minCols - 1)];
            txt = char(strjoin(rest(k0:kEnd), newline));
            tok = regexp(txt, pat, 'tokens', 'lineanchors');
            if isempty(tok)
                return
            end
            data = str2double(vertcat(tok{:}));
        end

        function values = parseNumericValues(line)
            tokens = regexp(upper(line), '[-+]?(?:\d+\.?\d*|\.\d+)(?:[DE][-+]?\d+)?', 'match');
            if isempty(tokens)
                values = [];
                return
            end
            tokens = replace(string(tokens), "D", "E");
            values = str2double(tokens);
        end

        function fig = plotFarField3D(ff, geometry, feed)
            % Tabbed window: "Far Field" (3-D wireframe pattern, azimuth and
            % elevation polar cuts driven by 5-degree sliders) and "View Antenna".
            az = ff.azimuthDeg(:).';
            el = ff.elevationDeg(:).';
            gainDb = ff.gainDb;
            if isempty(az) || isempty(el) || isempty(gainDb)
                error("Far-field data is empty.");
            end
            rangeDb = ff.dynamicRangeDb;
            gainMax = max(gainDb(:), [], "omitnan");
            % With ground NEC gives nothing below the horizon. Add a row at
            % elevation -90 (no data -> radius 0) so the pattern closes at the
            % center instead of ending in an open cut.
            if ff.hasGround && min(el) >= 0
                el = [-90, el];
                gainDb = [nan(1, numel(az)); gainDb];
            end
            cutColor = [0.85 0.15 0.15];
            tpColor  = [0.20 0.80 0.20];                  % trace point
            ink = [0.15 0.15 0.15];

            fig = figure("Name", ff.title, "Color", "w");
            tg = uitabgroup(fig);
            tabFF  = uitab(tg, "Title", "Far Field",    "BackgroundColor", "w");
            tabAnt = uitab(tg, "Title", "View Antenna", "BackgroundColor", "w");

            % ================= 3-D pattern (wireframe) =================
            ax3d = axes("Parent", tabFF, "Position", [0.03 0.26 0.50 0.70]);
            hold(ax3d, "on")

            [AZ, EL] = meshgrid(az, el);
            r = nec5Handler.patternRadius(gainDb, gainMax, rangeDb);
            [X, Y, Z] = sph2cart(deg2rad(AZ), deg2rad(EL), r);

            strideAz = 1;
            strideEl = 1;
            if numel(az) > 1, strideAz = max(1, round(10 / median(diff(az)))); end
            if numel(el) > 1, strideEl = max(1, round(10 / median(diff(el)))); end
            ia = unique([1:strideAz:numel(az), numel(az)]);
            ie = unique([1:strideEl:numel(el), numel(el)]);
            fullCircle = (max(az) - min(az)) > 300;
            if fullCircle
                ia = [ia, 1];                             % close the seam
            end
            cdata = gainDb;
            cdata(isnan(cdata)) = gainMax - rangeDb;
            surf(ax3d, X(ie,ia), Y(ie,ia), Z(ie,ia), cdata(ie,ia), ...
                "FaceColor", "none", "EdgeColor", "interp", "LineWidth", 0.6);
            colormap(ax3d, jet(256))
            ax3d.CLim = [gainMax - rangeDb, gainMax];

            % ground: filled disc so the pattern sits on a plane 
            if ff.hasGround
                t = linspace(0, 2*pi, 181);
                fill3(ax3d, 1.05*cos(t), 1.05*sin(t), zeros(size(t)), [0.6 0.5 0.4], ...
                    "FaceAlpha", 0.12, "EdgeColor", [0.5 0.4 0.3]);
            end

            trace3D = plot3(ax3d, NaN, NaN, NaN, "-", "Color", cutColor, "LineWidth", 2.5);
            axis(ax3d, "equal")
            axis(ax3d, "vis3d")
            grid(ax3d, "on")
            box(ax3d, "on")
            xlabel(ax3d, "X")
            ylabel(ax3d, "Y")
            zlabel(ax3d, "Z")
            title(ax3d, ff.title)
            view(ax3d, 35, 25)

            % ================= polar cut (true gain in dBi) =================
            axCut = polaraxes("Parent", tabFF, "Position", [0.58 0.26 0.38 0.62]);
            nec5Handler.initPolar(axCut, gainMax);
            lineCut = polarplot(axCut, NaN, NaN, "-", "Color", cutColor, "LineWidth", 2);
            markerCut = polarplot(axCut, NaN, NaN, "o", "MarkerSize", 9, ...
                "MarkerFaceColor", tpColor, "MarkerEdgeColor", "k");
            marker3D = plot3(ax3d, NaN, NaN, NaN, "o", "MarkerSize", 9, ...
                "MarkerFaceColor", tpColor, "MarkerEdgeColor", "k");

            % ================= cut selector + azimuth and elevation sliders (5-degree steps) =================
            [~, iPk] = max(gainDb(:), [], "omitnan");
            [iEl, iAz] = ind2sub(size(gainDb), iPk);
            pkAz = az(iAz);
            pkEl = el(iEl);

            azRange = [-180 180];
            elLo = min(el);
            if ff.hasGround, elLo = max(elLo, 0); end     % nothing is computed below ground
            elRange = [ceil(elLo / 5) * 5, floor(max(el) / 5) * 5];
            if elRange(2) <= elRange(1), elRange(2) = elRange(1) + 5; end
            azVal = min(max(round(pkAz / 5) * 5, azRange(1)), azRange(2));
            elVal = min(max(round(pkEl / 5) * 5, elRange(1)), elRange(2));

            mkText = @(pos) uicontrol(tabFF, "Style", "text", "String", "", ...
                "Units", "normalized", "Position", pos, "HorizontalAlignment", "left", ...
                "BackgroundColor", "w", "ForegroundColor", ink, "FontSize", 10);
            % Interruptible off + BusyAction cancel: dragged events are dropped
            % Using queueed caused erratic slider behavior.
            mkSlider = @(pos, rng, val) uicontrol(tabFF, "Style", "slider", ...
                "Units", "normalized", "Position", pos, ...
                "Min", rng(1), "Max", rng(2), "Value", val, ...
                "SliderStep", [min(5/(rng(2)-rng(1)), 1), min(15/(rng(2)-rng(1)), 1)], ...
                "Interruptible", "off", "BusyAction", "cancel");

            cutPopup = uicontrol(tabFF, "Style", "popupmenu", ...
                "String", {"Azimuth cut", "Elevation cut"}, "FontSize", 10, ...
                "Units", "normalized", "Position", [0.04 0.205 0.20 0.04]);
            azLabel  = mkText([0.04 0.165 0.30 0.03]);
            azSlider = mkSlider([0.04 0.135 0.45 0.028], azRange, azVal);
            elLabel  = mkText([0.04 0.095 0.30 0.03]);
            elSlider = mkSlider([0.04 0.065 0.45 0.028], elRange, elVal);
            readout = uicontrol(tabFF, "Style", "text", "String", "", ...
                "Units", "normalized", "Position", [0.56 0.02 0.42 0.16], ...
                "HorizontalAlignment", "left", "BackgroundColor", "w", ...
                "ForegroundColor", ink, "FontSize", 10);

            % ================= view antenna tab =================
            axAnt = axes("Parent", tabAnt);
            nec5Handler.drawGeometry(axAnt, geometry, feed, ff.hasGround);

            % ---- shared state + callbacks
            if fullCircle
                AZp = [AZ, AZ(:,1) + 360];  ELp = [EL, EL(:,1)];  Gp = [gainDb, gainDb(:,1)];
            else
                AZp = AZ;  ELp = EL;  Gp = gainDb;
            end
            fig.UserData = struct( ...
                "AZp", AZp, "ELp", ELp, "Gp", Gp, ...
                "gainMax", gainMax, "rangeDb", rangeDb, ...
                "hasGround", ff.hasGround, "pkAz", pkAz, "pkEl", pkEl, ...
                "tabGroup", tg, "tabFF", tabFF, "tabAnt", tabAnt, ...
                "ax3d", ax3d, "axCut", axCut, "axAnt", axAnt, ...
                "trace3D", trace3D, "marker3D", marker3D, ...
                "lineCut", lineCut, "markerCut", markerCut, ...
                "cutPopup", cutPopup, "azSlider", azSlider, "elSlider", elSlider, ...
                "azLabel", azLabel, "elLabel", elLabel, "readout", readout);

            cutPopup.Callback = @(~,~) nec5Handler.onModeChange(fig);
            azSlider.Callback = @(~,~) nec5Handler.updateCuts(fig, true);
            elSlider.Callback = @(~,~) nec5Handler.updateCuts(fig, true);
            try      % live update while dragging
                addlistener(azSlider, "ContinuousValueChange", @(~,~) nec5Handler.updateCuts(fig, false));
                addlistener(elSlider, "ContinuousValueChange", @(~,~) nec5Handler.updateCuts(fig, false));
            catch
            end

            nec5Handler.applyLightStyle(fig);
            nec5Handler.updateCuts(fig, true);
            drawnow
        end

        function onModeChange(fig)
            setappdata(fig, "lastCut", []);           % force a redraw
            nec5Handler.updateCuts(fig, true);
        end

        function updateCuts(fig, snap)
            % Redraws the selected cut and moves the trace point to the
            % (azimuth, elevation) set by the two sliders.
            s = fig.UserData;
            az = nec5Handler.snap5(s.azSlider, snap);
            el = nec5Handler.snap5(s.elSlider, snap);
            mode = s.cutPopup.Value;

            key = [az el mode];
            if isequal(getappdata(fig, "lastCut"), key)
                return                                % 5-degree step
            end
            setappdata(fig, "lastCut", key);
            deg = char(176);

            % ---- gain at the trace point
            g0 = interp2(s.AZp, s.ELp, s.Gp, az, el, "linear", NaN);
            r0 = nec5Handler.patternRadius(g0, s.gainMax, s.rangeDb);
            [x0, y0, z0] = sph2cart(deg2rad(az), deg2rad(el), r0);
            set(s.marker3D, "XData", x0, "YData", y0, "ZData", z0);

            if mode == 1
                % azimuth cut: sweep azimuth at the selected elevation
                azA = -180:1:180;
                elA = el * ones(size(azA));
                g = interp2(s.AZp, s.ELp, s.Gp, azA, elA, "linear", NaN);
                nec5Handler.setCut(s.lineCut, s.trace3D, azA, elA, g, s, azA);
                s.axCut.ThetaLim = [0 360];
                s.axCut.Title.String = nec5Handler.cutTitle( ...
                    sprintf("Azimuth cut at elevation %d%s", el, deg), g, azA, deg);
                thetaTP = az;
            else
                % elevation cut: vertical plane through the selected azimuth and az+180
                psi = 0:1:360;
                elV = psi;
                azV = az * ones(size(psi));
                m = psi > 90 & psi <= 270;
                elV(m) = 180 - psi(m);
                azV(m) = az + 180;
                m = psi > 270;
                elV(m) = psi(m) - 360;
                azV = mod(azV + 180, 360) - 180;
                g = interp2(s.AZp, s.ELp, s.Gp, azV, elV, "linear", NaN);
                nec5Handler.setCut(s.lineCut, s.trace3D, azV, elV, g, s, psi);
                if s.hasGround
                    s.axCut.ThetaLim = [0 180];       % nothing is computed below ground
                else
                    s.axCut.ThetaLim = [0 360];
                end
                s.axCut.Title.String = nec5Handler.cutTitle( ...
                    sprintf("Elevation cut at azimuth %d%s", az, deg), g, psi, deg);
                thetaTP = mod(el, 360);
            end
            s.markerCut.ThetaData = deg2rad(thetaTP);
            s.markerCut.RData = r0;

            % ---- readout
            if isnan(g0)
                gtxt = "Gain: no data at this direction";
            else
                gtxt = sprintf("Gain: %.2f dBi   (%.2f dB below peak)", g0, s.gainMax - g0);
            end
            s.readout.String = { ...
                sprintf("Trace point:  azimuth %d%s,  elevation %d%s", az, deg, el, deg); ...
                char(gtxt); ...
                sprintf("Peak gain: %.2f dBi at azimuth %g%s, elevation %g%s", ...
                    s.gainMax, s.pkAz, deg, s.pkEl, deg)};
            s.azLabel.String = sprintf("Azimuth: %d%s", az, deg);
            s.elLabel.String = sprintf("Elevation: %d%s", el, deg);

            drawnow limitrate nocallbacks
        end

        function setCut(polarLine, line3D, azq, elq, g, s, theta)
            % Draws one cut on the polar axes and as a trace on the 3-D pattern,
            % both with the same radius scale.
            if nargin < 7, theta = azq; end
            rr = nec5Handler.patternRadius(g, s.gainMax, s.rangeDb);
            polarLine.ThetaData = deg2rad(theta);
            polarLine.RData = rr;

            [x, y, z] = sph2cart(deg2rad(azq), deg2rad(elq), rr);
            set(line3D, "XData", x, "YData", y, "ZData", z);
        end

        function t = cutTitle(head, g, angles, deg)
            [mx, i] = max(g, [], "omitnan");
            if isempty(mx) || isnan(mx)
                t = {char(head); 'no data in this cut'};
            else
                t = {char(head); sprintf('peak %.2f dBi at %d%s', mx, angles(i), deg)};
            end
        end

        function v = snap5(sl, snap)
            v = round(sl.Value / 5) * 5;
            v = min(max(v, sl.Min), sl.Max);
            if snap, sl.Value = v; end
        end

        function initPolar(ax, gainMax)
            % Radial axis uses the same compressed scale as the 3-D pattern
            % (radius = 10^(dB/40)); the outer edge is the peak gain and the
            % rings are labeled with real gain in dBi.
            hold(ax, "on")
            ax.ThetaZeroLocation = "right";
            ax.ThetaDir = "counterclockwise";
            ax.ThetaTick = 0:30:330;
            top = floor(gainMax / 5) * 5;
            vals = top - [0 5 10 15 20 30];
            ticks = 10 .^ ((vals - gainMax) / 40);
            [ticks, ix] = sort(ticks);
            vals = vals(ix);
            rlim(ax, [0 1])
            rticks(ax, ticks)
            rticklabels(ax, compose("%g", vals))
            ax.RAxisLocation = 45;
        end

        function drawGeometry(ax, G, feed, hasGround)
            % 3-D wireframe of the structure with ground plane 
            cla(ax)
            hold(ax, "on")
            n = height(G);
            Xl = [G.X1 G.X2 nan(n,1)].';
            Yl = [G.Y1 G.Y2 nan(n,1)].';
            Zl = [G.Z1 G.Z2 nan(n,1)].';
            plot3(ax, Xl(:), Yl(:), Zl(:), "-", "Color", [0.1 0.25 0.8], "LineWidth", 1.5);

            allP = [G.X1 G.Y1 G.Z1; G.X2 G.Y2 G.Z2];
            lo = min(allP, [], 1);
            hi = max(allP, [], 1);

            if hasGround
                pad = 0.1 * max(hi(1:2) - lo(1:2));
                gx = [lo(1)-pad, hi(1)+pad, hi(1)+pad, lo(1)-pad];
                gy = [lo(2)-pad, lo(2)-pad, hi(2)+pad, hi(2)+pad];
                fill3(ax, gx, gy, zeros(1,4), [0.6 0.5 0.4], ...
                    "FaceAlpha", 0.15, "EdgeColor", [0.5 0.4 0.3]);
            end

            w = feed.wire;
            sg = feed.segment;
            if w >= 1 && w <= n
                nseg = G.Segments(w);
                sa = abs(sg);
                if sa < 1 || sa > nseg, sa = 1; end
                if sg < 0, tt = (sa - 1) / nseg; else, tt = sa / nseg; end
                p1 = [G.X1(w) G.Y1(w) G.Z1(w)];
                p2 = [G.X2(w) G.Y2(w) G.Z2(w)];
                fp = p1 + tt * (p2 - p1);
                plot3(ax, fp(1), fp(2), fp(3), "o", "MarkerSize", 8, ...
                    "MarkerFaceColor", [0.85 0.2 0.2], "MarkerEdgeColor", "k");
            end

            axis(ax, "equal")
            grid(ax, "on")
            box(ax, "on")
            xlabel(ax, "X (m)")
            ylabel(ax, "Y (m)")
            zlabel(ax, "Z (m)")
            title(ax, "Antenna geometry")
            view(ax, 35, 25)
        end

        function applyLightStyle(fig)
            % White backgroung, dark ink
            try
                theme(fig, "light");
            catch
            end
            fig.Color = "w";
            ink = [0.15 0.15 0.15];
            axs = [findall(fig, "Type", "axes"); findall(fig, "Type", "polaraxes")];
            for k = 1:numel(axs)
                a = axs(k);
                a.Color = "w";
                for prop = ["XColor","YColor","ZColor","ThetaColor","RColor","GridColor"]
                    if isprop(a, prop), a.(prop) = ink; end
                end
                try
                    a.Title.Color = ink;
                catch
                end
            end
        end

        function exportAxes(ax, file)
            exportgraphics(ax, file, "BackgroundColor", "white", "Resolution", 200);
        end
    end
end