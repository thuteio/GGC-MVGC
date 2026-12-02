function nmi_score = NMI(true_labels, pred_labels)
[~, nmi_score, ~] = cvi3(true_labels, pred_labels);
end
