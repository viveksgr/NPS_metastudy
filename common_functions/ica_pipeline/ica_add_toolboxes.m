function ica_add_toolboxes()
% ICA_ADD_TOOLBOXES  Put the external toolboxes the ICA pipeline needs on the path.
%
%   FastICA               - the ICA algorithm (fastica.m)
%   SPM12                 - image I/O + display backend for CANlab
%   CanlabCore            - fmri_data/atlas objects, montage(), load_atlas, resample_space
%   Neuroimaging_Pattern_Masks - anatomical underlays + the canlab2024 atlases
%   MasksPrivate          - the signature weight images (NPS, SIIPS, ...) that
%                           apply_all_signatures / load_image_set resolve by bare
%                           filename, e.g. weights_NSF_grouppred_cvpcr.img.
%                           Without it build_dataframes dies at the signature
%                           step with "CANNOT FIND IMAGES". (The old Basic_code.m
%                           got this for free by genpath-ing all of Toolboxes.)
%
% >>> EDIT these five paths to match your machine. <<<

FASTICA  = 'C:\Work\Toolboxes\FastICA-master';
SPM12    = 'C:\Work\Toolboxes_general\spm12';
CANLAB   = 'C:\Work\Toolboxes\CanlabCore\CanlabCore';
PATTERNS = 'C:\Work\Toolboxes\Neuroimaging_Pattern_Masks';
PRIVMASK = 'C:\Work\Toolboxes\MasksPrivate-master';

addpath(FASTICA);
addpath(SPM12);                 % SPM root only (not genpath)
addpath(genpath(CANLAB));
addpath(genpath(PATTERNS));
if exist(PRIVMASK,'dir')
    addpath(genpath(PRIVMASK));
else
    warning('ica_add_toolboxes:noPrivateMasks', ...
        ['MasksPrivate not found at %s -- apply_all_signatures will fail with ' ...
         '"CANNOT FIND IMAGES". Point PRIVMASK at your copy.'], PRIVMASK);
end
end
