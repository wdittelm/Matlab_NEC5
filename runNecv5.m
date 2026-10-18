function results = runNecv5(spreadsheetFile, necExe, workDir, startMhz, stopMhz)
arguments
    spreadsheetFile (1,1) string
    necExe (1,1) string = ""
    workDir (1,1) string = tempdir
    startMhz (1,1) double = null
    stopMhz (1,1) double = null
end

if ~isfolder(workDir)
    mkdir(workDir);
end

% spreadsheetFile can be a local .xlsx path or a Google Sheets URL
geometry = readtable(spreadsheetFile, Sheet="Geometry");
runCfg = readtable(spreadsheetFile, Sheet="Run");

mustHaveVars(geometry, ["X1","Y1","Z1","X2","Y2","Z2","Radius","Segments"]);
mustHaveVars(runCfg, ["StepMHz","FeedWire","FeedSegment","FeedVoltage"]);

inputFile = fullfile(workDir, "model.nec");
outputFile = fullfile(workDir, "nec.out");
writeNecDeck(inputFile, geometry, runCfg);

if strlength(necExe) > 0
    cmd = sprintf('"%s" "%s" "%s"', necExe, inputFile, outputFile);
    disp("Calling NECv5 Engine..");
    [status, cmdout] = system(cmd);
    if status ~= 0
        error("NECv5 failed:\n%s", cmdout);
    end
else
    warning("Skipping NEC run because necExe is empty.");
end

if ~isfile(outputFile)
    error("NECv5 output file was not created: %s", outputFile);
end

outLines = readlines(outputFile);
detectNecOutputErrors(outLines, outputFile);

swrData = parseSwrFromNecOut(outLines);
ff = parseFarFieldFromNecOut(outLines);

results = struct();
results.inputs = struct( ...
    "spreadsheetFile", spreadsheetFile, ...
    "necExe", necExe, ...
    "workDir", workDir, ...
    "inputFile", inputFile, ...
    "outputFile", outputFile);

results.geometry = geometry;
results.runConfig = runCfg;

results.swrGraph = struct( ...
    "title", "SWR vs Frequency", ...
    "xLabel", "Frequency (MHz)", ...
    "yLabel", "SWR", ...
    "frequencyMHz", swrData(:,1), ...
    "swr", swrData(:,2), ...
    "figureHandle", []);

mustHaveVars(ff, ["frequencyMHz", "azimuthDeg", "elevationDeg", "gainDb"]);

freqMHz = unique(ff.frequencyMHz);
freqMHz = freqMHz(1);

ff = ff(ff.frequencyMHz == freqMHz, :);

azimuthDeg = unique(ff.azimuthDeg);
elevationDeg = unique(ff.elevationDeg);

[AZ, EL] = meshgrid(azimuthDeg, elevationDeg);
gainDb = reshape(ff.gainDb, numel(elevationDeg), numel(azimuthDeg));

results.farFieldGraph = struct( ...
    "title", "3-D Far-Field Pattern", ...
    "xLabel", "Azimuth (deg)", ...
    "yLabel", "Elevation (deg)", ...
    "frequencyMHz", freqMHz, ...
    "azimuthDeg", azimuthDeg, ...
    "elevationDeg", elevationDeg, ...
    "gainDb", gainDb, ...
    "gainMaxDb", max(gainDb(:)), ...
    "figureHandle", []);

plotNecResults(results);

end

function mustHaveVars(tbl, vars)
names = string(tbl.Properties.VariableNames);
missing = vars(~ismember(vars, names));
if ~isempty(missing)
    error("Missing spreadsheet columns: %s", strjoin(missing, ", "));
end
end

function writeNecDeck(inputFile, geometry, runCfg)
fid = fopen(inputFile, 'w');
c = onCleanup(@() fclose(fid));

fprintf(fid, "CM Spreadsheet-driven NEC input\n");
fprintf(fid, "CE\n");

for k = 1:height(geometry)
    r = geometry(k,:);
    fprintf(fid, "GW %d %d %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n", ...
        k, r.Segments, r.X1, r.Y1, r.Z1, r.X2, r.Y2, r.Z2, r.Radius);
end

fprintf(fid, "GE 0\n");

fprintf(fid, "EX 0 %d %d 0 1.0 0.0\n", runCfg.FeedWire(1), runCfg.FeedSegment(1));
fprintf(fid, "FR 0 1 0 0 %.6f %.6f\n", runCfg.StartMHz(1), runCfg.StepMHz(1));
fprintf(fid, "RP 0 1 1 1000 0.0 0.0 1.0 1.0\n");
fprintf(fid, "EN\n");
end

function detectNecOutputErrors(lines, outputFile)
u = upper(strtrim(lines));
isError = false(size(u));

for k = 1:numel(u)
    line = u(k);

    if contains(line, "NO ERROR") || contains(line, "0 ERROR")
        continue;
    end

    isError(k) = ~isempty(regexp(line, '\b(ERROR|FATAL|ABORT|UNRECOVERABLE|SEGMENTATION FAULT|INVALID)\b', 'once'));
end

badLines = lines(isError & strlength(strtrim(lines)) > 0);

if ~isempty(badLines)
    error("NECv5 reported errors in %s:\n%s", outputFile, strjoin(badLines, newline));
end
end

function swrData = parseSwrFromNecOut(lines)
candidates = {
    ["FREQUENCY","SWR"]
    ["FREQ","SWR"]
    ["FREQUENCY","VSWR"]
    ["FREQ","VSWR"]
};

for k = 1:numel(candidates)
    headerIdx = findSectionHeader(lines, candidates{k});
    if ~isempty(headerIdx)
        swrData = parseNumericSection(lines, headerIdx + 1, 2);
        if ~isempty(swrData)
            return
        end
    end
end

error("Could not locate an SWR table in the NEC .out file.");
end

function ff = parseFarFieldFromNecOut(lines)
candidates = {
    ["FREQUENCY","AZIMUTH","ELEVATION","GAIN"]
    ["FREQ","AZIMUTH","ELEVATION","GAIN"]
    ["FREQUENCY","THETA","PHI","GAIN"]
    ["FREQ","THETA","PHI","GAIN"]
};

for k = 1:numel(candidates)
    headerIdx = findSectionHeader(lines, candidates{k});
    if ~isempty(headerIdx)
        ffData = parseNumericSection(lines, headerIdx + 1, 4);
        if ~isempty(ffData)
            ff = array2table(ffData(:,1:4), ...
                "VariableNames", ["frequencyMHz","azimuthDeg","elevationDeg","gainDb"]);
            return
        end
    end
end

error("Could not locate a far-field table in the NEC .out file.");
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
collecting = false;

for k = startIdx:numel(lines)
    line = strtrim(lines(k));

    if line == ""
        if collecting
            break
        else
            continue
        end
    end

    values = parseNumericValues(line);

    if numel(values) >= minCols
        collecting = true;
        data(end+1, :) = values(1:minCols).'; %#ok<AGROW>
    elseif collecting
        break
    end
end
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

function plotNecResults(results)
figure
plot(results.swrGraph.frequencyMHz, results.swrGraph.swr, 'LineWidth', 1.5)
grid on
xlabel(results.swrGraph.xLabel)
ylabel(results.swrGraph.yLabel)
title(results.swrGraph.title)

figure
plotFarField3D(results.farFieldGraph)
end

function plotFarField3D(ff)
az = ff.azimuthDeg(:).';
el = ff.elevationDeg(:).';
gainDb = ff.gainDb;

if isempty(az) || isempty(el) || isempty(gainDb)
    error("Far-field data is empty.");
end

fig = figure("Name", ff.title, "Color", "w");

ax3d = axes("Parent", fig, "Position", [0.05 0.12 0.42 0.76]);
hold(ax3d, "on")

[AZ, EL] = meshgrid(az, el);

gainMax = max(gainDb(:), [], "omitnan");
r = 10.^((gainDb - gainMax) / 20);
[X, Y, Z] = sph2cart(deg2rad(AZ), deg2rad(EL), r);

surf(ax3d, X, Y, Z, ...
    "FaceColor", [0.75 0.75 0.75], ...
    "EdgeColor", "none", ...
    "FaceAlpha", 0.12);

traceLine3D = plot3(ax3d, NaN, NaN, NaN, "k-", "LineWidth", 2);
axis(ax3d, "equal")
axis(ax3d, "vis3d")
grid(ax3d, "on")
xlabel(ax3d, "X")
ylabel(ax3d, "Y")
zlabel(ax3d, "Z")
title(ax3d, ff.title)
view(ax3d, 45, 25)
camlight(ax3d)
lighting(ax3d, "gouraud")

ax2d = polaraxes("Parent", fig, "Position", [0.55 0.12 0.40 0.76]);
ax2d.ThetaZeroLocation = "top";
ax2d.ThetaDir = "clockwise";
hold(ax2d, "on")

traceLine2D = polarplot(ax2d, NaN, NaN, "k-", "LineWidth", 2);
title(ax2d, "Selected Cut")

cutType = uicontrol(fig, "Style", "popupmenu", ...
    "String", {"Azimuth cut", "Elevation cut"}, ...
    "Units", "normalized", ...
    "Position", [0.05 0.92 0.18 0.04], ...
    "Callback", @updateTrace);

cutValue = uicontrol(fig, "Style", "edit", ...
    "String", "0", ...
    "Units", "normalized", ...
    "Position", [0.25 0.92 0.10 0.04], ...
    "Callback", @updateTrace);

infoBox = annotation(fig, "textbox", [0.55 0.92 0.40 0.05], ...
    "String", "", ...
    "EdgeColor", "none", ...
    "HorizontalAlignment", "left");

updateTrace();
drawnow

    function updateTrace(~, ~)
        mode = cutType.Value;
        angle = str2double(cutValue.String);
        if isnan(angle)
            angle = 0;
            cutValue.String = "0";
        end

        gainMin = min(gainDb(:), [], "omitnan");
        gainMax = max(gainDb(:), [], "omitnan");
        gainOffset = -gainMin + 1;

        if mode == 1
            cutAngles = -90:1:90;
            azTrace = angle * ones(size(cutAngles));
            elTrace = cutAngles;
            cutName = "Azimuth cut";
            angleLabel = "Azimuth";
            thetaLim = [-90 90];
        else
            cutAngles = -180:1:180;
            azTrace = cutAngles;
            elTrace = angle * ones(size(cutAngles));
            cutName = "Elevation cut";
            angleLabel = "Elevation";
            thetaLim = [-180 180];
        end

        gainTrace = interp2(AZ, EL, gainDb, azTrace, elTrace, "linear", NaN);

        if all(isnan(gainTrace))
            traceLine2D.ThetaData = 0;
            traceLine2D.RData = 0;
            set(traceLine3D, "XData", NaN, "YData", NaN, "ZData", NaN);
            infoBox.String = "No data for this cut angle.";
            drawnow
            return
        end

        rho = gainTrace + gainOffset;
        rTrace3D = 10.^((gainTrace - gainMax) / 20);
        [x, y, z] = sph2cart(deg2rad(azTrace), deg2rad(elTrace), rTrace3D);

        set(traceLine3D, "XData", x, "YData", y, "ZData", z);
        traceLine2D.ThetaData = deg2rad(cutAngles);
        traceLine2D.RData = rho;

        rticks(ax2d, linspace(min(rho), max(rho), 5))
        rlim(ax2d, [min(rho) max(rho)])
        thetalim(ax2d, thetaLim)

        title(ax2d, sprintf("%s | %s = %.1f deg", cutName, angleLabel, angle))
        infoBox.String = sprintf("Gain min: %.2f dBi   Gain max: %.2f dBi", gainMin, gainMax);

        drawnow
    end
end