data['Genes'] = data['Protein'].str.split('|').str[1].str.split('_').str[0]
data['Runs'] = data['originalRUN'].str.split('_').str[0] + '_' + data['originalRUN'].str.split('_').str[1] + '_' + data['originalRUN'].str.split('_').str[2]
data = data.iloc[:,[1,3,4]]
pivot_df = data.pivot_table(
    index=['Genes'],
    columns='Runs',
    values='LogIntensities'
).reset_index()
pivot_df.iloc[:,1:] = 10 ** pivot_df.iloc[:,1:]
pivot_df.to_csv('20260609_Zika_Shawn.csv',index=False)