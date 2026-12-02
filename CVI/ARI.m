function ARI_value = ARI(true_labels, cluster_labels)

[ARI_value, ~, ~] = cvi3(true_labels, cluster_labels);
end
