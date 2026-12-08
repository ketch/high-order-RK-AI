W=[[()]]
for l in range(11): W.append([(0,)+w for w in W[-1]]+[(1,)+w for w in W[-1]])
WORDS_ALL=[w for l in W for w in l]
