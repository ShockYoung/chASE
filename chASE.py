import os
import sys
import argparse
import pysam
import numpy as np
import pandas as pd
from scipy.stats import poisson
from scipy.stats import binom
from scipy.stats import combine_pvalues
from scipy.stats import hmean
from scipy.stats import cauchy
from statsmodels.stats.multitest import multipletests

__version__ = '1.1.1'

def read_values(FORMAT,SAMPLE) :
    FORMAT = FORMAT.split(':')
    SAMPLE = SAMPLE.split(':')
    values = {}
    for i, key in enumerate(FORMAT) :
        values[key] = SAMPLE[i]
    return values

def read_annotation(INFO) :
    INFO = INFO.split(';')
    annotation = {'MetaSVM':'', 'PolyPhen2':'', 'SIFT':'', 'FREQ':'', 'COMMON':'False'}
    for i in INFO :
        if i.startswith('RU') :
            annotation['RU'] = i.split('=')[1]
        if i.startswith('ANN') :
            ANN = i.split('|')
            annotation['TYPE'] = ANN[1]
            annotation['IMPACT'] = ANN[2]
            annotation['GENE'] = ANN[3]
            annotation['HGVSc'] = ANN[9]
            annotation['HGVSp'] = ANN[10]
        if i.startswith('dbNSFP_MetaSVM_pred') :
            annotation['MetaSVM'] = i.split('=')[1]
        if i.startswith('dbNSFP_Polyphen2_HDIV_pred') :
            annotation['PolyPhen2'] = i.split('=')[1]
        if i.startswith('dbNSFP_SIFT_pred') :
            annotation['SIFT'] = i.split('=')[1]
        if i.startswith('COMMON') :
            annotation['COMMON'] = 'True'
        if i.startswith('FREQ') :
            annotation['FREQ'] = i.split('=')[1]
		
    return annotation

def calculate_Strelka_AF(DATA,ALT) :
    ref_cnt = float(DATA['AD'].split(',')[0])
    alt_cnt = float(DATA['AD'].split(',')[1])
    try :
        AF = alt_cnt/(ref_cnt+alt_cnt)
    except :
        AF = 0
    return AF

def is_rare(FREQ) :
	FREQ = FREQ.split('|')
	for i in FREQ :
		db = i.split(':')[0]
		freq = i.split(':')[1].split(',')

def identify_TCGA_col_idx(col) :
	for idx, colname in enumerate(col) :
		if idx < 9 : continue
		if colname[13:15] == '10' or colname[13:15] == '11' or colname[13:15] == '12':
			normal_col = idx
			print ('Column %s (%s) identified as normal' %(str(idx), colname))
		if colname[13:15] == '01' or colname[13:15] == '03':
			tumor_col = idx
			print ('Column %s (%s) identified as tumor' %(str(idx), colname))
	return normal_col, tumor_col

def identify_col_idx(col, normal_id, tumor_id) :
	for idx, colname in enumerate(col) :
		if idx < 9 : continue
		if normal_id in colname :
			normal_col = idx
			print ('Column %s (%s) identified as normal' %(str(idx), colname))
		if tumor_id in colname :
			tumor_col = idx
			print ('Column %s (%s) identified as tumor' %(str(idx), colname))
	return normal_col, tumor_col

def read_VCF(vcf_file, sample, normal_id, tumor_id, classification, copynumber, RNA, is_TCGA = False) :
    vcf_file = open('%s'%vcf_file,'r')
    df = pd.DataFrame(columns = ['SAMPLE',
                                 'CHROM',
                                 'POS',
                                 'REF',
                                 'ALT',
                                 'ID',
                                 'GENE',
                                 'HGVSp',
                                 'TYPE',
                                 'FREQ',
                                 'IMPACT',
                                 'MetaSVM',
                                 'PolyPhen2',
                                 'SIFT',
                                 'AF_normalDNA',
                                 'AF_tumorDNA',
                                 'AF_tumorRNA',
                                 'DP_tumorRNA',
                                 'nREF_tumorRNA',
                                 'nALT_tumorRNA',
                                 'PE_tumorRNA',
                                 'Copy_Number',
                                 'Major_Copy_Number',
                                 'Minor_Copy_Number',
                                 'CLASSIFICATION'])
    df['DP_tumorRNA'] = df['DP_tumorRNA'].astype(int)
    df['Copy_Number'] = df['Copy_Number'].astype(int)
    df['Major_Copy_Number'] = df['Major_Copy_Number'].astype(int)
    df['Minor_Copy_Number'] = df['Minor_Copy_Number'].astype(int)

    for line in vcf_file :
        line = line.rstrip()
        col = line.split('\t')

        if line[:2] == '##' :
            if 'source=FilterMutectCalls' in line :
                caller = 'Mutect2'
            elif 'source=strelka' in line :
                caller = 'Strelka'
            continue
        if col[0] == '#CHROM' :
            if is_TCGA == True :
                print('Identifying tumor and normal sample with TCGA samples name')
                normal_col, tumor_col = identify_TCGA_col_idx(col)
            else :
                print('Identifying tumor and normal sample with user input')
                normal_col, tumor_col = identify_col_idx(col, normal_id, tumor_id)
            continue

        CHROM = col[0]
        POS = col[1]
        ID = col[2]
        REF = col[3]
        ALT = col[4]
        key = CHROM+':'+POS
        INFO = col[7]
        FORMAT = col[8]
        NORMAL = col[normal_col]
        TUMOR = col[tumor_col]

        annotation = read_annotation(INFO)
        normal = read_values(FORMAT, NORMAL)
        tumor = read_values(FORMAT, TUMOR)

        #if 'RU' in annotation : continue
        if annotation['HGVSp'] == '' : continue
        if normal['GT'] == '1/1' : continue

        if caller == 'Mutect2' :
            AF_normalDNA = normal['AF']
            AF_tumorDNA = tumor['AF']

        if caller == 'Strelka' :
            if normal['FT'] != 'PASS' : continue
            if tumor['FT'] != 'PASS' : continue
            AF_normalDNA = calculate_Strelka_AF(normal,ALT)
            AF_tumorDNA = calculate_Strelka_AF(tumor,ALT)

        CN, major_CN, minor_CN = read_CN(CHROM, POS, copynumber)

        AF_tumorRNA, DP_tumorRNA, PE_tumorRNA, nREF_tumorRNA, nALT_tumorRNA = read_RNA(CHROM, POS, REF, ALT, RNA)

        df.loc[key] = {'SAMPLE':sample,
                       'CHROM':CHROM,
                       'POS':POS,
                       'REF':REF,
                       'ALT':ALT,
                       'ID':ID,
                       'GENE':annotation['GENE'],
                       'HGVSp':annotation['HGVSp'],
                       'TYPE':annotation['TYPE'],
                       'FREQ':annotation['FREQ'],
                       'IMPACT':annotation['IMPACT'],
                       'MetaSVM':annotation['MetaSVM'],
                       'PolyPhen2':annotation['PolyPhen2'],
                       'SIFT':annotation['SIFT'],
                       'AF_normalDNA':float(AF_normalDNA),
                       'AF_tumorDNA':float(AF_tumorDNA),
                       'AF_tumorRNA':float(AF_tumorRNA),
                       'DP_tumorRNA':DP_tumorRNA,
                       'nREF_tumorRNA':nREF_tumorRNA,
                       'nALT_tumorRNA':nALT_tumorRNA,
                       'PE_tumorRNA':PE_tumorRNA,
                       'Copy_Number':CN,
                       'Major_Copy_Number':major_CN,
                       'Minor_Copy_Number':minor_CN,
                       'CLASSIFICATION':classification}
    return df

def read_CN(CHROM, POS, copynumber) :
	CN = '.'
	major_CN = '.'
	minor_CN = '.'
	for i, seg in  copynumber[copynumber['Chromosome'] == CHROM].iterrows() :
		if seg['Start'] <= int(POS) <= seg['End'] :
			CN = int(seg['Copy_Number'])
			major_CN = int(seg['Major_Copy_Number'])
			minor_CN = int(seg['Minor_Copy_Number'])
	return CN, major_CN, minor_CN

def read_filtering(aln):
	if np.mean(aln.query_qualities) < 20 :
		return False
	elif aln.mapping_quality < 20 :
		return False
	else :
		return True

def read_RNA(CHR, POS, REF, ALT, RNA) :

	if ',' in ALT :
		ALT = ALT.split(',')[0]

	if len(REF) == 1 and len(ALT) == 1 : ## SNV ##
		#counts = RNA.count_coverage(CHR,int(POS)-1,int(POS), read_callback = read_filtering)
		counts = RNA.count_coverage(CHR,int(POS)-1,int(POS))
		count = {}
		count['A'] = counts[0][0]
		count['C'] = counts[1][0]
		count['G'] = counts[2][0]
		count['T'] = counts[3][0]

		RNA_DP = count['A'] + count['C'] + count['G'] + count['T']
		RNA_REF = count[REF]
		RNA_ALT = count[ALT]

		if count[REF] + count[ALT] == 0 :
			RNA_AF = float(0)
			RNA_PE = '-'
		else :
			RNA_AF = float(count[ALT]) / ( float(count[REF]) + float(count[ALT]) )
			RNA_PE = calculate_PE(CHR, POS, RNA, 0)

	else : ## INDEL ##
		RNA_REF = '.'
		RNA_ALT = '.'
		indel_length = abs( len(ALT) - len(REF) )
		DP_list = []
		INDEL_list = []
		#for pileupcolumn in RNA.pileup(CHR, int(POS)-1, int(POS)+indel_length, min_mapping_quality=20, min_base_quality=20) :
		for pileupcolumn in RNA.pileup(CHR, int(POS)-1, int(POS)+indel_length) :
			if pileupcolumn.pos < int(POS) or pileupcolumn.pos > int(POS)+indel_length : continue ## targetting only INDEL region ##
			DP_list.append(pileupcolumn.n)
			RNA_INS = 0
			RNA_DEL = 0
			for pileupread in pileupcolumn.pileups:
				if pileupread.is_refskip :
					RNA_INS += 1
				elif pileupread.is_del :
					RNA_DEL += 1
			INDEL_list.append(RNA_INS)
			INDEL_list.append(RNA_DEL)
		if len(DP_list) == 0 :
			RNA_DP = 0
			RNA_AF = float(0)
			RNA_PE = '-'
		else :
			RNA_DP = max(DP_list)
			RNA_AF = float(max(INDEL_list)) / float(RNA_DP)
			RNA_PE = calculate_PE(CHR, POS, RNA, indel_length)

	return RNA_AF, RNA_DP, RNA_PE, RNA_REF, RNA_ALT

def calculate_PE(CHR, POS, RNA, indel_length) :
	PE_list = []
	for read in RNA.fetch(CHR,int(POS)-1,int(POS)+indel_length) :
		mapping_error = 10 ** ( -read.mapping_quality / 10.0 )
		try :
			idx = read.get_reference_positions(full_length=True).index(int(POS)-1)
			base_error = 10 ** ( -read.query_qualities[idx] / 10.0 )
		except ValueError :
			base_error = 0
		PE = mapping_error + base_error - ( mapping_error * base_error )
		PE_list.append(PE)
	if len(PE_list) == 0 :
		RNA_PE = '-'
	else :
		RNA_PE = sum(PE_list) / len(PE_list)
	return RNA_PE


def call_ASE(df, sample, classification) :
    ASE_columns = ['SAMPLE',
                                         'CHROM',
                                         'GENE',
                                         'AF_normalDNA',
                                         'AF_tumorDNA',
                                         'AF_tumorRNA',
                                         'delta_AF_DNA',
                                         'delta_AF_RNA',
                                         'Copy_Number',
                                         'Major_Copy_Number',
                                         'Minor_Copy_Number',
                                         'Nonsense',
                                         'DP_tumorRNA',
                                         'expected_MA',
                                         'observed_MA',
                                         'PE_tumorRNA',
                                         'pASE_Poisson_Edgington',
                                         'pASE_Poisson_PE_Edgington',
                                         'pASE_Poisson_Stouffer',
                                         'pASE_Poisson_hmean',
                                         'pASE_Poisson_ACAT',
                                         'pASE_binom_Edgington',
                                         'pASE_binom_PE_Edgington',
                                         'pASE_binom_Stouffer',
                                         'pASE_binom_hmean',
                                         'pASE_binom_ACAT',
                                         'CLASSIFICATION']
    ASE_rows = []
    for gene in df.GENE.unique() :
        df_gene = df.loc[df['GENE'] == gene]
        chrom = df_gene.CHROM.unique()[0]
        AF_normalDNA_list = []
        AF_tumorDNA_list = []
        AF_tumorRNA_list = []
        DP_tumorRNA_list = []
        CN_list = []
        Major_CN_list = []
        Minor_CN_list = []
        Nonsense_list = []
        delta_AF_DNA_list = []
        delta_AF_RNA_list = []
        expected_MA_list = []
        observed_MA_list = []
        PE_tumorRNA_list = []
        PNE_tumorRNA_list = []
        pvalue_poisson_list = []
        pvalue_binom_list = []
        weight_list = []

        for index, row in df_gene.iterrows():
            ### variant filtering
            if row['PE_tumorRNA'] == '-' : continue
            if float(row['PE_tumorRNA']) > 0.1 : continue
            if int(row['DP_tumorRNA']) < 5 : continue
            if len(row['REF']) > 1 or len(row['ALT']) > 1 : continue
            if round(row['AF_tumorDNA'],1) == 0 and round(row['AF_tumorRNA'],1) == 0 : continue

            ### determine major allele
            nREF_tumorRNA = int( row['nREF_tumorRNA'] )
            nALT_tumorRNA = int( row['nALT_tumorRNA'] )
            nTotal_tumorRNA = nREF_tumorRNA + nALT_tumorRNA
            if nREF_tumorRNA < nALT_tumorRNA :
                expected_MA = nTotal_tumorRNA * row['AF_tumorDNA']
                expected_MA_list.append(round(expected_MA))
                observed_MA = nALT_tumorRNA
                observed_MA_list.append(round(observed_MA))
            else :
                expected_MA = nTotal_tumorRNA * ( 1 - row['AF_tumorDNA'] )
                expected_MA_list.append(round(expected_MA))
                observed_MA = nREF_tumorRNA
                observed_MA_list.append(round(observed_MA))

            ### calculate Poisson p-value
            poisson_left_tail = poisson(expected_MA).cdf(observed_MA)
            poisson_right_tail = poisson(expected_MA).sf(observed_MA)
            pvalue_poisson = min( poisson_left_tail, poisson_right_tail )

            ### calculate binomial p-value
            ### expected fraction of the major allele, based on DNA
            if nREF_tumorRNA < nALT_tumorRNA :
                expected_AF_MA = row['AF_tumorDNA']
            else :
                expected_AF_MA = 1 - row['AF_tumorDNA']
            if expected_AF_MA == 0 :
                expected_AF_MA = 0.0001
            binom_left_tail = binom(nTotal_tumorRNA, expected_AF_MA).cdf(observed_MA)
            binom_right_tail = binom(nTotal_tumorRNA, expected_AF_MA).sf(observed_MA-1)
            pvalue_binom = min( binom_left_tail, binom_right_tail )

            ### add values that survived filtering
            AF_normalDNA_list.append(round(row['AF_normalDNA'],2))
            AF_tumorDNA_list.append(round(row['AF_tumorDNA'],2))
            AF_tumorRNA_list.append(round(row['AF_tumorRNA'],2))
            DP_tumorRNA_list.append(row['DP_tumorRNA'])
            CN_list.append(row['Copy_Number'])
            Major_CN_list.append(row['Major_Copy_Number'])
            Minor_CN_list.append(row['Minor_Copy_Number'])
            delta_AF_DNA = abs( row['AF_tumorDNA'] - row['AF_normalDNA'] )
            delta_AF_RNA = abs( row['AF_tumorRNA'] - row['AF_tumorDNA'] )
            delta_AF_DNA_list.append(delta_AF_DNA)
            delta_AF_RNA_list.append(delta_AF_RNA)
            if row['TYPE'] == 'stop_gained' :
                Nonsense_list.append(row['HGVSp'])
            PE_tumorRNA_list.append(round(float(row['PE_tumorRNA']),3))
            PNE_tumorRNA_list.append(1 - float(row['PE_tumorRNA']))
            pvalue_poisson_list.append(pvalue_poisson)
            pvalue_binom_list.append(pvalue_binom)
            weight_list.append(row['DP_tumorRNA'] / sum(df_gene['DP_tumorRNA']))

        if len(weight_list) == 0 : continue

        dAF_DNA = sum(delta_AF_DNA_list) / len(delta_AF_DNA_list)
        dAF_RNA = sum(delta_AF_RNA_list) / len(delta_AF_RNA_list)

        #if len(weight_list) == 0 :
        #    pASE_poisson_edgington = 1
        #    pASE_poisson_PE_edgington = 1
        #    pASE_poisson_stouffer = 1
        #    pASE_poisson_hmean = 1
        #    pASE_poisson_ACAT = 1
        #    pASE_binom_edgington = 1
        #    pASE_binom_PE_edgington = 1
        #    pASE_binom_stouffer = 1
        #    pASE_binom_hmean = 1
        #    pASE_binom_ACAT = 1
        #else :
        ### combine all p-values in a gene
        pASE_poisson_edgington = edgington(pvalue_poisson_list, weight_list)
        pASE_poisson_PE_edgington = PE_edgington(pvalue_poisson_list, weight_list, PNE_tumorRNA_list)
        pASE_poisson_stouffer = combine_pvalues(pvalue_poisson_list, method = 'stouffer', weights = weight_list)[1]
        pASE_poisson_hmean = hmean(pvalue_poisson_list, weights = weight_list)
        pASE_poisson_ACAT = acat_test(pvalue_poisson_list, weights=weight_list)
        pASE_binom_edgington = edgington(pvalue_binom_list, weight_list)
        pASE_binom_PE_edgington = PE_edgington(pvalue_binom_list, weight_list, PNE_tumorRNA_list)
        pASE_binom_stouffer = combine_pvalues(pvalue_binom_list, method = 'stouffer', weights = weight_list)[1]
        pASE_binom_hmean = hmean(pvalue_binom_list, weights = weight_list)
        pASE_binom_ACAT = acat_test(pvalue_binom_list, weights=weight_list)

        ASE_rows.append({'SAMPLE':sample,
                                        'CHROM':chrom,
                                        'GENE':gene,
                                        'AF_normalDNA':'|'.join(map(str,AF_normalDNA_list)),
                                        'AF_tumorDNA':'|'.join(map(str,AF_tumorDNA_list)),
                                        'AF_tumorRNA':'|'.join(map(str,AF_tumorRNA_list)),
                                        'delta_AF_DNA':round(dAF_DNA,2),
                                        'delta_AF_RNA':round(dAF_RNA,2),
                                        'Copy_Number':'|'.join(map(str,CN_list)),
                                        'Major_Copy_Number':'|'.join(map(str,Major_CN_list)),
                                        'Minor_Copy_Number':'|'.join(map(str,Minor_CN_list)),
                                        'Nonsense':'|'.join(map(str,Nonsense_list)),
                                        'DP_tumorRNA':'|'.join(map(str,DP_tumorRNA_list)),
                                        'expected_MA':'|'.join(map(str,expected_MA_list)),
                                        'observed_MA':'|'.join(map(str,observed_MA_list)),
                                        'PE_tumorRNA':'|'.join(map(str,PE_tumorRNA_list)),
                                        'pASE_Poisson_Edgington':pASE_poisson_edgington,
                                        'pASE_Poisson_PE_Edgington':pASE_poisson_PE_edgington,
                                        'pASE_Poisson_Stouffer':pASE_poisson_stouffer,
                                        'pASE_Poisson_hmean':pASE_poisson_hmean,
                                        'pASE_Poisson_ACAT':pASE_poisson_ACAT,
                                        'pASE_binom_Edgington':pASE_binom_edgington,
                                        'pASE_binom_PE_Edgington':pASE_binom_PE_edgington,
                                        'pASE_binom_Stouffer':pASE_binom_stouffer,
                                        'pASE_binom_hmean':pASE_binom_hmean,
                                        'pASE_binom_ACAT':pASE_binom_ACAT,
                                        'CLASSIFICATION':classification})
    return pd.DataFrame(ASE_rows, columns = ASE_columns)

def edgington(pvalues, weights) :
	weighted_pvalues = []
	for p, w in zip(pvalues, weights) :
		weighted_pvalues.append( w * p )
	combined_pvalue = sum(weighted_pvalues)
	return combined_pvalue

def PE_edgington(pvalues, weights, non_errors) :
	weighted_values = []
	for p, w, ne in zip(pvalues, weights, non_errors) :
		weighted_values.append( ne * w * ( 1 - p ) )
	combined_pvalue = 1 - sum(weighted_values)
	return combined_pvalue

def acat_test(pvalues,weights=None):
    '''acat_test()
    Aggregated Cauchy Assocaition Test
    A p-value combination method using the Cauchy distribution.
    
    Inspired by: https://github.com/yaowuliu/ACAT/blob/master/R/ACAT.R
    
    Author: Ryan Neff
    
    Inputs:
        pvalues: <list or numpy array>
            The p-values you want to combine.
        weights: <list or numpy array>, default=None
            The weights for each of the p-values. If None, equal weights are used.
    
    Returns:
        pval: <float>
            The ACAT combined p-value.
    '''
    if any(np.isnan(pvalues)):
        raise Exception("Cannot have NAs in the p-values.")
    if any([(i>1)|(i<0) for i in pvalues]):
        raise Exception("P-values must be between 0 and 1.")
    if any([i==1 for i in pvalues])&any([i==0 for i in pvalues]):
        raise Exception("Cannot have both 0 and 1 p-values.")
    if any([i==0 for i in pvalues]):
        print("Warn: p-values are exactly 0.")
        return 0
    if any([i==1 for i in pvalues]):
        print("Warn: p-values are exactly 1.")
        return 1
    if weights==None:
        weights = [1/len(pvalues) for i in pvalues]
    elif len(weights)!=len(pvalues):
        raise Exception("Length of weights and p-values differs.")
    elif any([i<0 for i in weights]):
        raise Exception("All weights must be positive.")
    else:
        weights = [i/len(weights) for i in weights]
    
    pvalues = np.array(pvalues)
    weights = np.array(weights)
    
    if any([i<1e-16 for i in pvalues])==False:
        cct_stat = sum(weights*np.tan((0.5-pvalues)*np.pi))
    else:
        is_small = [i<(1e-16) for i in pvalues]
        is_large = [i>=(1e-16) for i in pvalues]
        cct_stat = sum((weights[is_small]/pvalues[is_small])/np.pi)
        cct_stat += sum(weights[is_large]*np.tan((0.5-pvalues[is_large])*np.pi))

    if cct_stat > 1e15 :
        pval = (1/cct_stat)/np.pi
    else :
        pval = 1 - cauchy.cdf(cct_stat)
    
    return pval

def calculate_FDR(df, column) :
	df['FDR'] = multipletests(df.pASE_Poisson_Edgington, method = 'fdr_bh')[1]
	return df

if __name__ == '__main__' :

	parser = argparse.ArgumentParser(prog="chASE", description="Chasing allele-specific expression throughout Normal DNA, Tumor DNA, and Tumor RNA")
	parser.add_argument('-id','--SAMPLEID', default='', help = 'Sample Name')
	parser.add_argument('-s','--SOMATIC', default='', help = 'Somatic VCF file (optional; somatic variants are skipped if not given)')
	parser.add_argument('-g','--GERMLINE', default='', help = 'Germline VCF file')
	parser.add_argument('-n','--NORMAL', default='normal', help = 'Normal column identifier in VCF')
	parser.add_argument('-t','--TUMOR', default='tumor', help = 'Tumor column identifier in VCF')
	parser.add_argument('-cn','--COPYNUMBER', default='', help = 'Allele-specifc copynumber file')
	parser.add_argument('-rna','--RNA', default='', help = 'RNA BAM file')
	parser.add_argument('-o','--OUTPATH', default='', help = 'Path for output files')
	parser.add_argument('-tcga','--TCGA', action = 'store_true', help = 'Flag if the input files are TCGA data. (Tool will automatically detect normal and tumor sample by its name)')
	parser.add_argument('--version', action = 'version', version = '%(prog)s ' + __version__)
	args = parser.parse_args()

	if args.COPYNUMBER == '' :
		print ('## WARNING: Copynumber file not detected.')
		copynumber = pd.DataFrame(columns = ['GDC_Aliquot','Chromosome','Start','End','Copy_Number','Major_Copy_Number','Minor_Copy_Number'])
	else :
		copynumber = pd.read_csv(args.COPYNUMBER, sep = '\t', header = 0)

	RNA = pysam.AlignmentFile('%s'%args.RNA, "rb" )

	if args.SOMATIC != '' :
		somatic = read_VCF(args.SOMATIC, args.SAMPLEID, args.NORMAL, args.TUMOR, 'somatic', copynumber, RNA, args.TCGA)
		somatic.to_csv('%s/%s.somatic.chASE.txt'%(args.OUTPATH,args.SAMPLEID), sep = '\t', index = False)

	germline = read_VCF(args.GERMLINE, args.SAMPLEID, args.NORMAL, args.TUMOR, 'germline', copynumber, RNA, args.TCGA)
	germline = germline[germline.AF_normalDNA > 0.05]
	germline = germline[germline.AF_normalDNA < 0.95]
	if args.SOMATIC != '' :
		germline = germline.drop(somatic.index, errors = 'ignore')
	germline.to_csv('%s/%s.germline.chASE.txt'%(args.OUTPATH,args.SAMPLEID), sep = '\t', index = False)

	germlineASE_report = call_ASE(germline, args.SAMPLEID, 'germline')
	germlineASE_report = calculate_FDR(germlineASE_report, 'pASE_Poisson_Edgington')
	germlineASE_report.to_csv('%s/%s.germline.chASE.report.txt'%(args.OUTPATH,args.SAMPLEID), sep = '\t', index = False)
	germlineASE_report = germlineASE_report[germlineASE_report.FDR < 0.05]
	germlineASE_report = germlineASE_report[germlineASE_report.delta_AF_RNA > 0.1]
	germlineASE_report.to_csv('%s/%s.germline.chASE.report.ASE_FDR.txt'%(args.OUTPATH,args.SAMPLEID), sep = '\t', index = False)

	if args.SOMATIC != '' :
		somaticASE_report = call_ASE(somatic, args.SAMPLEID, 'somatic')
		somsomaticASE_report = calculate_FDR(somaticASE_report, 'pASE_Poisson_Edgington')
		somaticASE_report.to_csv('%s/%s.somatic.chASE.report.txt'%(args.OUTPATH,args.SAMPLEID), sep = '\t', index = False)
		somaticASE_report = somaticASE_report[somaticASE_report.FDR < 0.05]
		somaticASE_report = somaticASE_report[somaticASE_report.delta_AF_RNA > 0.1]
		somaticASE_report.to_csv('%s/%s.somatic.chASE.report.ASE_FDR.txt'%(args.OUTPATH,args.SAMPLEID), sep = '\t', index = False)
