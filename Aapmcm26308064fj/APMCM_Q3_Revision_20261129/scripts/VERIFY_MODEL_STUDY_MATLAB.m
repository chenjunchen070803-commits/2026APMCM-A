function VERIFY_MODEL_STUDY_MATLAB
% Read-only MAT transport checks; no model fitting, plotting or GPU use.
maxNumCompThreads(2);
root = fileparts(fileparts(mfilename('fullpath')));
out = fullfile(root,'model_study');
s = load(fullfile(out,'FINAL_PLOT_BUNDLE.mat'));
t = load(fullfile(out,'fullchain_shift','FULLCHAIN_SHIFT_BUNDLE.mat'));
fields = fieldnames(s);
assert(all(cellfun(@isvarname,fields)),'Invalid MATLAB variable name');
assert(isequal(size(s.common),[614 418]));
assert(abs(nnz(s.gmm_k2_core)*0.0004-1.1860)<1e-10);
assert(abs(nnz(s.gmm_k3_core)*0.0004-1.2220)<1e-10);
assert(abs(nnz(s.gmm_k4_core)*0.0004-1.4116)<1e-10);
assert(isequal(s.canonical_core,s.gmm_k3_core));
assert(abs(nnz(s.coupled_newlocal_newscreen_coupled)*0.0004-1.8868)<1e-10);
names = {'east20','west20','north20','south20'};
expected = [1.2192 1.2236 1.2140 1.2288];
for k = 1:numel(names)
    core = t.([names{k} '_shift_core']);
    support = t.([names{k} '_paired_support']);
    assert(~any(core & ~support,'all'));
    assert(abs(nnz(core)*0.0004-expected(k))<1e-10);
end
result = struct('passed',true,'matlab_release',version('-release'), ...
    'main_fields',numel(fields),'shape',[614 418], ...
    'baseline_core_km2',nnz(s.gmm_k3_core)*0.0004, ...
    'coupled_core_km2',nnz(s.coupled_newlocal_newscreen_coupled)*0.0004, ...
    'read_only',true,'gpu_used',false);
f = fopen(fullfile(out,'MATLAB_TRANSPORT_VERIFICATION.json'),'w');
assert(f>0); c = onCleanup(@()fclose(f));
fprintf(f,'%s',jsonencode(result,'PrettyPrint',true));
disp(result);
end
