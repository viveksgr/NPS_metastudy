function files = save_fig(pth, varargin)
% SAVE_FIG  Write one figure as vector PDF + MATLAB .fig + raster PNG.
%
%   save_fig('outputs/fig_thing.png')            % -> .pdf, .fig, .png
%   save_fig('outputs/fig_thing')                % same; extension optional
%   save_fig(pth, 'Formats', {'pdf','png'})      % subset
%   save_fig(pth, 'Figure', h, 'Resolution', 600)
%   files = save_fig(pth)                        % paths actually written
%
% Any extension on `pth` is ignored -- the format list decides what is written,
% so existing calls that pass a .png path now also get the PDF and .fig. A
% relative `pth` resolves against the repo root via nps_path, so figures land in
% <repo>/outputs whatever the current directory is.
%
% Options
%   'Formats'    default {'pdf','fig','png'}; any of pdf/fig/png/jpg/eps/svg
%   'Figure'     handle (default gcf)
%   'Resolution' dpi for raster formats (default 300)
%   'Vector'     true (default) writes a true vector PDF/EPS; false rasterizes
%                inside the PDF, which is what you want for montages
%   'Quiet'      suppress the per-file printout (default true)
%
% TRANSPARENCY CAVEAT
%   PDF/EPS have no alpha channel, so exportgraphics('ContentType','vector')
%   drops it: jittered subject dots drawn with MarkerFaceAlpha and violin
%   patches come out opaque in the vector file (the PNG keeps them). That is
%   usually the right trade for a figure going to print, but if a panel depends
%   on overplotting being see-through, pass 'Vector',false for it so the PDF
%   embeds a raster at 'Resolution' dpi instead. MATLAB's own transparency
%   warning is suppressed here because it fires on nearly every figure in this
%   repo and says nothing actionable.
%
% See also EXPORTGRAPHICS, SAVEFIG.

p = inputParser;
addParameter(p,'Formats',{'pdf','fig','png'},@(x)iscellstr(x)||isstring(x)||ischar(x));
addParameter(p,'Figure',[],@(x)isempty(x)||isgraphics(x,'figure'));
addParameter(p,'Resolution',300,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'Vector',true,@islogical);
addParameter(p,'Quiet',true,@islogical);
parse(p,varargin{:});

fig = p.Results.Figure;
if isempty(fig), fig = gcf; end
fmts = lower(cellstr(p.Results.Formats));
res  = p.Results.Resolution;

% Resolve against the repo root, so a relative path writes to <repo>/outputs
% rather than to wherever pwd happens to be. Absolute paths pass through.
[d, base] = fileparts(nps_path(char(pth)));
if ~isempty(d) && ~exist(d,'dir'), mkdir(d); end
stem = fullfile(d, base);

files = {};
prev = warning('off','MATLAB:print:ContentTypeImageSuggested');
cleanup = onCleanup(@() warning(prev));

for k = 1:numel(fmts)
    f = fmts{k};
    out = [stem '.' f];
    try
        switch f
            case 'fig'
                savefig(fig, out);
            case {'pdf','eps','svg'}
                if p.Results.Vector
                    exportgraphics(fig, out, 'ContentType','vector', ...
                        'BackgroundColor','white');
                else
                    exportgraphics(fig, out, 'ContentType','image', ...
                        'Resolution', res, 'BackgroundColor','white');
                end
            case {'png','jpg','jpeg','tif','tiff'}
                exportgraphics(fig, out, 'Resolution', res, ...
                    'BackgroundColor','white');
            otherwise
                warning('save_fig:format','unknown format "%s", skipped', f);
                continue
        end
        files{end+1} = out;   %#ok<AGROW>
        if ~p.Results.Quiet, fprintf('  wrote %s\n', out); end
    catch ME
        % Fall back to print() for the vector formats, whose exportgraphics
        % path can fail on figures built by the CANlab montage backend.
        done = false;
        if any(strcmp(f,{'pdf','eps'}))
            try
                drv = ['-d' strrep(f,'pdf','pdf')];
                print(fig, out, drv, '-vector', '-bestfit');
                files{end+1} = out; %#ok<AGROW>
                done = true;
            catch
            end
        elseif strcmp(f,'png')
            try
                print(fig, out, '-dpng', sprintf('-r%d', res));
                files{end+1} = out; %#ok<AGROW>
                done = true;
            catch
            end
        end
        if ~done
            warning('save_fig:failed','could not write %s (%s)', out, ME.message);
        end
    end
end
end
