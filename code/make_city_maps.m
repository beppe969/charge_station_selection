function make_city_maps()
% MAKE_CITY_MAPS  The three charging networks over a real basemap.
%
%   Press Run. No arguments, nothing to edit if this file sits inside the
%   replication package (anywhere under it) or next to results/.
%
%   Produces fig_networks_basemap.pdf, the three-panel figure for the T-ITS
%   paper: one panel per city, marker area proportional to the ports a site
%   hosts, orange where the site has at least one DC fast port.
%
%   It reads results/inventory_access.csv and keeps exactly the records that
%   revised_primary_cities.py keeps,
%
%       classification == "public_only"  AND  within_source_count == True
%
%   so the totals printed to the console must match Table II: 251/1053,
%   168/598 and 310/998 sites and ports. The script checks this for you and
%   warns if anything drifts.
%
%   Needs the Mapping Toolbox and an internet connection: the street
%   basemaps are served by Esri. Without either, the maps still draw on
%   plain axes and the figure is still usable.

%% ----------------------------------------------------------------- setup
CITIES  = {'Washington', 'Chicago', 'Manhattan'};
LABELS  = {'Washington DC', 'Chicago', 'Manhattan'};
EXPECT  = [251 1053; 168 598; 310 998];     % sites, ports -- Table II
BASEMAP = 'streets-light';                  % muted, so the markers dominate
OUTFILE = 'fig_networks_basemap.pdf';
WIDTH_IN = 7.16;                            % IEEE double column
HEIGHT_IN = 3.25;
AREA_PER_PORT = 2.6;                        % marker area, points^2 per port
PAD = 0.08;                                 % fraction of span kept as margin
CITY_FS = 11;                               % city name
STAT_FS = 8;                                % the sites/ports line under it

GREY   = [0.42 0.42 0.42];
ORANGE = [0.82 0.34 0.17];

csvPath = locateAudit();
fprintf('Reading %s\n', csvPath);
T = readtable(csvPath, 'TextType', 'string');

keep = (T.classification == "public_only") & asLogical(T.within_source_count) ...
       & ~isnan(T.latitude) & ~isnan(T.longitude);
T = T(keep, :);

%% ------------------------------------------------------------- the figure
f = figure('Units', 'inches', 'Position', [1 1 WIDTH_IN HEIGHT_IN], ...
           'Color', 'w', 'PaperPositionMode', 'auto');

% The lat/lon rulers are switched off below, so the panels need almost no
% outer margin and the maps get the whole width.
left = 0.012; gap = 0.016;
panelW = (1 - 2*left - 2*gap) / 3;

haveMapping = ~isempty(which('geoaxes'));
if ~haveMapping
    warning('make_city_maps:noMapping', ...
        ['Mapping Toolbox not found. Drawing on plain axes, with no ' ...
         'basemap underneath.']);
end

for k = 1:numel(CITIES)
    S = sitesOf(T, CITIES{k});
    pos = [left + (k-1)*(panelW + gap), 0.02, panelW, 0.80];

    [latlim, lonlim] = windowAround(S.lat, S.lon, PAD);
    fast = S.dcfast > 0;
    area = AREA_PER_PORT * S.ports;

    if haveMapping
        gx = geoaxes(f, 'Position', pos);
        hold(gx, 'on');
        try
            geobasemap(gx, BASEMAP);
        catch err
            warning('make_city_maps:noBasemap', ...
                'Could not load the "%s" basemap (%s). Continuing without it.', ...
                BASEMAP, err.message);
        end
        geoscatter(gx, S.lat(~fast), S.lon(~fast), area(~fast), ...
                   'filled', 'MarkerFaceColor', GREY, ...
                   'MarkerEdgeColor', 'w', 'LineWidth', 0.3, ...
                   'MarkerFaceAlpha', 0.85, 'DisplayName', 'AC only');
        geoscatter(gx, S.lat(fast), S.lon(fast), area(fast), ...
                   'filled', 'MarkerFaceColor', ORANGE, ...
                   'MarkerEdgeColor', 'w', 'LineWidth', 0.4, ...
                   'DisplayName', 'site with DC fast');
        geolimits(gx, latlim, lonlim);
        gx.Grid = 'off';
        gx.FontName = 'Times New Roman';
        gx.FontSize = 6.5;
        % Hide the latitude/longitude rulers: at this panel size the tick
        % labels get clipped and MATLAB flips them to the right-hand side on
        % some panels. The scale ruler geoaxes draws by itself gives the
        % reader the distance scale anyway.
        try
            gx.LatitudeAxis.Visible  = 'off';
            gx.LongitudeAxis.Visible = 'off';
        catch
            gx.LatitudeLabel.String  = '';
            gx.LongitudeLabel.String = '';
        end
        ax = gx;
    else
        % no basemap: keep the km axes, so leave room for their labels
        plainPos = pos + [0.035 0.10 -0.045 -0.12];
        ax = axes(f, 'Position', plainPos); %#ok<LAXES>
        hold(ax, 'on');
        [x, y] = flatKm(S.lat, S.lon);
        scatter(ax, x(~fast), y(~fast), area(~fast), GREY, 'filled', ...
                'MarkerEdgeColor', 'w', 'LineWidth', 0.3, ...
                'MarkerFaceAlpha', 0.85, 'DisplayName', 'AC only');
        scatter(ax, x(fast), y(fast), area(fast), ORANGE, 'filled', ...
                'MarkerEdgeColor', 'w', 'LineWidth', 0.4, ...
                'DisplayName', 'site with DC fast');
        axis(ax, 'equal');
        xlabel(ax, 'east of centroid [km]');
        if k == 1, ylabel(ax, 'north of centroid [km]'); end
        ax.FontName = 'Times New Roman';
        ax.FontSize = 7;
        box(ax, 'on');
    end

    nSites = numel(S.lat);
    nPorts = sum(S.ports);
    nFast  = sum(S.dcfast);
    statLine = sprintf('%d sites, %d ports', nSites, nPorts);
    try
        % R2020b and later: a real subtitle, so the city name can be larger
        title(ax, LABELS{k}, 'FontName', 'Times New Roman', ...
              'FontSize', CITY_FS, 'FontWeight', 'normal');
        subtitle(ax, statLine, 'FontName', 'Times New Roman', ...
                 'FontSize', STAT_FS, 'Color', [0.25 0.25 0.25]);
    catch
        % older releases: two lines at one size
        title(ax, {LABELS{k}, statLine}, 'FontName', 'Times New Roman', ...
              'FontSize', STAT_FS + 1, 'FontWeight', 'normal');
    end

    % Top right, on an opaque white patch: over a street basemap a
    % transparent legend is unreadable, and the bottom corners are where
    % the scale ruler and the Esri credit sit.
    lg = legend(ax, 'Location', 'northeast');
    lg.FontName = 'Times New Roman';
    lg.FontSize = 6.5;
    lg.Box = 'on';
    lg.Color = 'w';
    lg.EdgeColor = [0.75 0.75 0.75];
    lg.LineWidth = 0.4;

    fprintf('  %-12s %4d sites, %5d ports, %3d fast at %2d sites (expected %4d, %5d)', ...
            CITIES{k}, nSites, nPorts, nFast, sum(fast), EXPECT(k,1), EXPECT(k,2));
    if nSites == EXPECT(k,1) && nPorts == EXPECT(k,2)
        fprintf('   ok\n');
    else
        fprintf('   <-- DOES NOT MATCH TABLE II\n');
    end
end

%% ------------------------------------------------------------------ save
% The basemap tiles are raster, so the PDF carries them as an embedded
% image while the markers and the text stay vector. 600 dpi keeps the
% tiles sharp in print.
exportgraphics(f, OUTFILE, 'ContentType', 'vector', 'Resolution', 600, ...
               'BackgroundColor', 'white');
fprintf('Written %s\n', fullfile(pwd, OUTFILE));
fprintf(['\nRemember: the basemap is third-party cartography. Credit it in ' ...
         'the caption\n(Esri and its data providers) and declare it on the ' ...
         'IEEE submission form.\n']);
end

% =========================================================================
function p = locateAudit()
% Walk up from this file looking for results/inventory_access.csv.
here = fileparts(mfilename('fullpath'));
d = here;
for up = 0:4
    cand = fullfile(d, 'results', 'inventory_access.csv');
    if isfile(cand), p = cand; return; end
    cand = fullfile(d, 'inventory_access.csv');
    if isfile(cand), p = cand; return; end
    d = fileparts(d);
    if isempty(d), break; end
end
error('make_city_maps:noData', ...
    ['Could not find results/inventory_access.csv near\n  %s\n' ...
     'Put this script inside the replication package, or edit ' ...
     'locateAudit().'], here);
end

% =========================================================================
function tf = asLogical(col)
% within_source_count arrives as logical, string or char depending on how
% the CSV was written and which MATLAB release reads it.
if islogical(col)
    tf = col;
elseif isnumeric(col)
    tf = col ~= 0;
else
    tf = strcmpi(strtrim(string(col)), "true");
end
end

% =========================================================================
function S = sitesOf(T, city)
% One row per distinct coordinate, port counts summed.
rows = T(T.city == city, :);
[g, lat, lon] = findgroups(rows.latitude, rows.longitude);
S.lat    = lat;
S.lon    = lon;
S.ports  = splitapply(@sum, rows.lvl1 + rows.lvl2 + rows.dcfast, g);
S.dcfast = splitapply(@sum, rows.dcfast, g);
alive = S.ports > 0;
S.lat = S.lat(alive); S.lon = S.lon(alive);
S.ports = S.ports(alive); S.dcfast = S.dcfast(alive);
end

% =========================================================================
function [latlim, lonlim] = windowAround(lat, lon, pad)
% Square-ish window in ground distance, so the three panels stay comparable.
lat0 = mean(lat);
halfLat = (max(lat) - min(lat)) / 2;
halfLon = (max(lon) - min(lon)) / 2 * cosd(lat0);
half = max(halfLat, halfLon) * (1 + pad);
latlim = mean([min(lat) max(lat)]) + [-half half];
lonlim = mean([min(lon) max(lon)]) + [-half half] / cosd(lat0);
end

% =========================================================================
function [x, y] = flatKm(lat, lon)
% Local equirectangular projection in kilometres, as in the paper.
lat0 = mean(lat); lon0 = mean(lon);
y = (lat - lat0) * 110.574;
x = (lon - lon0) * 111.320 * cosd(lat0);
end
