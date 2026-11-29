function RUN_ALL_AND_ZIP()
% Run all six APMCM Q1 figures, then package the outputs for feedback.
% MATLAB R2024a, requires no original TIFF archive or Python installation.
root = fileparts(fileparts(mfilename('fullpath')));
outDir = fullfile(root, 'figures', 'matlab_output');
logFile = fullfile(root, 'MATLAB_RUN_LOG.txt');
try
    fprintf('=== APMCM Q1: plotting all six figures ===\n');
    RUN_Q1_NATURE_FIGURES();

    names = {'Q1_Fig01_protocol', 'Q1_Fig02_ablation', ...
        'Q1_Fig03_error_analysis', 'Q1_Fig04_robustness', ...
        'Q1_Fig05_real_cases', 'Q1_Fig06_feature_importance'};
    for k = 1:numel(names)
        assert(isfile(fullfile(outDir, [names{k} '.png'])), ...
            'Missing PNG output: %s', names{k});
        assert(isfile(fullfile(outDir, [names{k} '.pdf'])), ...
            'Missing PDF output: %s', names{k});
    end

    fid = fopen(logFile, 'w', 'n', 'UTF-8');
    assert(fid > 0, 'Unable to write execution log.');
    fprintf(fid, 'APMCM Q1 all-six-figures output\n');
    fprintf(fid, 'MATLAB: %s\n', version);
    fprintf(fid, 'Run timestamp: %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
    fprintf(fid, 'Figures: 6; files: 6 PNG + 6 PDF\n');
    fprintf(fid, 'Processing: plotting only, based on packaged CSV/MAT. No network or model training.\n');
    for k=1:numel(names)
        fprintf(fid, '%s: PNG and PDF generated\n', names{k});
    end
    fclose(fid);

    reviewDir = fullfile(root,'SEND_BACK_TO_CHATGPT');
    if isfolder(reviewDir), rmdir(reviewDir,'s'); end
    mkdir(reviewDir);
    for k=1:numel(names)
        copyfile(fullfile(outDir,[names{k} '.png']),reviewDir);
        copyfile(fullfile(outDir,[names{k} '.pdf']),reviewDir);
    end
    copyfile(logFile,reviewDir);
    fid = fopen(fullfile(reviewDir,'README_SEND_BACK.txt'),'w','n','UTF-8');
    if fid > 0
       fprintf(fid, 'MATLAB figure outputs: figures 1-6.\n');
       fprintf(fid, 'Send SEND_BACK_TO_CHATGPT.zip to ChatGPT for figure review.\n');
       fprintf(fid, 'The plots are generated from CSV/MAT source-backed data.\n');
       fclose(fid);
    end
    archivePath = fullfile(root,'SEND_BACK_TO_CHATGPT.zip');
    if isfile(archivePath), delete(archivePath); end
    zip(archivePath,'SEND_BACK_TO_CHATGPT',root);
    fprintf('\nSUCCESS: six figures exported.\n');
    fprintf('Output folder: %s\n',outDir);
    fprintf('ZIP to upload to chat: %s\n',archivePath);
catch ME
    fid = fopen(fullfile(root,'MATLAB_RUN_ERROR.txt'),'w','n','UTF-8');
    if fid > 0
        fprintf(fid,'%s\n',getReport(ME,'extended','hyperlinks','off'));
        fclose(fid);
    end
    fprintf(2,'Plotting stopped. Please send MATLAB_RUN_ERROR.txt and the command-window error.\n');
    rethrow(ME);
end
end
