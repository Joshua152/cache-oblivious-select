import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

# ==========================================
# 1. DATA ENTRY
# ==========================================
# X-axis categories (Sparsity / 1-prob)
labels = ['0.001', '0.01', '0.1', '0.5', '0.9']

# Algorithm Averages (Y-axis values from your spreadsheets)
bs_means = [25702767.3, 25264799.6, 25930494.9, 25301407.6, 25918030.9]
bs_block_means = [44876391.5, 45880167.9, 39318534.5, 43245480.5, 42374096.8]
mcl_means = [25307070.4, 67793456.7, 17624791.5, 10317214.2, 26207708.7]
spider_means = [55144115, 61636423, 56542054, 45824922, 58569030]
eytz_means = [16009300.2, 15006457.3, 19744059.6, 14839456.9, 19010709.4]
# veb_means = [36305851.3, 33624568.5, 43065962.8, 35271950.3, 44380016.1]
veb_means = [28214001.8, 28408403.6, 27505177, 27116399.6, 27709047.8]

# ==========================================
# 2. CHART SETUP
# ==========================================
x = np.arange(len(labels))  # the label locations
width = 0.15  # the width of the bars

fig, ax = plt.subplots(figsize=(14, 8), dpi=120)

# ==========================================
# 3. PLOTTING THE BARS
# ==========================================
rects1 = ax.bar(x - 2.5*width, bs_means, width, capsize=5, 
                label='Binary Search', color='#4C72B0', edgecolor='black', zorder=3)
rects2 = ax.bar(x - 1.5*width, bs_block_means, width, capsize=5, 
                label='Branchless Binary Search', color="#9E2EAF", edgecolor='black', zorder=3)
rects3 = ax.bar(x - 0.5*width, spider_means, width, capsize=5, 
                label='Spider', color="#E0F759", edgecolor='black', zorder=3)
rects4 = ax.bar(x + 0.5*width, mcl_means, width, capsize=5, 
                label='MCL Baseline', color='#DD8452', edgecolor='black', zorder=3)
rects5 = ax.bar(x + 1.5*width, eytz_means, width, capsize=5, 
                label='Eytzinger (BFS)', color='#55A868', edgecolor='black', zorder=3)
rects6 = ax.bar(x + 2.5*width, veb_means, width, capsize=5, 
                label='van Emde Boas', color='#C44E52', edgecolor='black', zorder=3)

# ==========================================
# 4. FORMATTING & LABELS
# ==========================================
# Add descriptive titles and labels
ax.set_xlabel('Bit Vector Density', fontsize=12, fontweight='bold')
ax.set_ylabel('L1 Data Cache Misses', fontsize=12, fontweight='bold')
ax.set_title('L1 Cache Performance of Select Algorithms by Density', fontsize=14, fontweight='bold', pad=15)
ax.set_xticks(x)
ax.set_xticklabels(labels, fontsize=11)

# Format the Y-axis to show "M" for millions (e.g., 20M instead of 20000000)
formatter = FuncFormatter(lambda y, pos: f'{y*1e-6:g}M')
ax.yaxis.set_major_formatter(formatter)

# Add a grid to make comparing heights easier (behind the bars)
ax.grid(axis='y', linestyle='--', alpha=0.7, zorder=0)

# Adjust the legend
ax.legend(loc='upper center', bbox_to_anchor=(0.5, 1.15), ncol=4, frameon=False, fontsize=10)

# Automatically adjust padding so nothing gets cut off
fig.tight_layout()

# ==========================================
# 5. SHOW & SAVE
# ==========================================
# Uncomment the line below if you want to save it directly to a high-res PDF or PNG
# plt.savefig('cache_miss_results.png', dpi=300, bbox_inches='tight')

plt.show()