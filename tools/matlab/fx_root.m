function r = fx_root()
% committed fixtures, or the git-ignored full-length set under CVP_FULL=1
sub = 'fixtures'; if strcmp(getenv('CVP_FULL'), '1'), sub = 'fixtures-local'; end
if strcmp(getenv('CVP_SVD'), '1'), sub = fullfile('fixtures-local', 'svd_parity'); end   % SVD excerpts, see fx_inputs
r = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'tests', sub);
end
