#!/bin/bash
# Main pipleine script for OrthoPhyl.
# See https://github.com/eamiddlebrook/OrthoPhyl/tree/main for details
echo "
Running...
   ____       __  __          ____  __          __
  / __ \_____/ /_/ /_  ____  / __ \/ /_  __  __/ /
 / / / / ___/ __/ __ \/ __ \/ /_/ / __ \/ / / / / 
/ /_/ / /  / /_/ / / / /_/ / ____/ / / / /_/ / /  
\____/_/   \__/_/ /_/\____/_/   /_/ /_/\__, /_/   
                                      /____/      
"

######################
# set up environment #
######################
echo "Loading required files..."

# grab the Orthophyl directory no matter where script was run from
#used for loading stuff from git repo
export script_home=$(dirname "$(readlink -f "$0")")

#############################################
######## Import funtions and stuff ##########
#############################################
# import main_script functions
source $script_home/script_lib/functions.sh
# functions_addem.sh is ReLeaf's library, but HMM_search (the hmmsearch-
#   against-precomputed-OGs primitive) is reused here too, by
#   HMM_ASSIGN_FROM_EXTERNAL/--hmm-assign-dir. Defines functions only (no
#   top-level side effects), so sourcing it here is safe even when
#   --hmm-assign-dir is never used. No name collisions with functions.sh
#   except the byte-identical safe_percent helper.
source $script_home/script_lib/functions_addem.sh
source $script_home/script_lib/run_setup.sh
source $script_home/script_lib/arg_parse.sh
#load custom aliases...might get rid of
shopt -s expand_aliases
source $script_home/script_lib/bash_utils_and_aliases.sh
if [[ ${##[@]} -lt 2 ]]
then 
	USAGE
	echo ""
	echo "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
	echo "No arguments provided to OrthoPhyl"
	echo "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
	echo "See GitHub page for useful tips"
	echo "github.com/eamiddlebrook/OrthoPhyl"
	exit 1
fi

#################################
### capture keyboard interups ###
#####    and run control_c   ####
#################################

#trap control_c SIGINT
trap control_c INT
############################################
####  import control file variables  #######
############################################

# if not in a singularity or docker container, grab the "conda init" section of .bash_profile or .bashrc 
#    and import paths to external programs and the conda environment
if [[ -z ${SINGULARITY_CONTAINER+x} ]] && [[ -z ${DOCKER+x} ]] && [[ -z ${APPTAINER_CONTAINER+x} ]]
then
    source $HOME/.bash_profile
    source $HOME/.bashrc
    source $script_home/control_file.paths || { printf '%s\n' "cannot open control_file.paths. This file is required for telling OrthoPhyl where to look for manually installed programs" | fold -s ; exit 1 ;}
fi


# Used to Catch all set variables later
tmpfile=$(mktemp)
declare -p > "$tmpfile"


# import pipeline defaults (will be overridden by command line args or -c control_file)
source $script_home/control_file.defaults || { printf '%s\n' "cannot open control_file.refaults. This file is required for telling OrthoPhyl what parameters to use if not provided on the CMD line" | fold -s ; exit 1 ;}




###################################################
#######  Handle command line Arguments ############
###################################################
#Setting Variables manually to override ones in control file
ARG_PARSE "$@"
test_args


############################################################
# print all variables set up to this point                #
# for debugging arg parsing                               #
# compare the output of declare -p at the begining and now#
# $tmpfile was created at the top of script               #
############################################################
#declare -p | diff "$tmpfile" - | grep "declare" | cut -d " " -f 4- > varables_set.txt
rm -f "$tmpfile"


#################################
# import control_file arguments #
#################################
if [[ -z ${control_file+x} ]]
then
	echo "All required args taken from command line"
else
	echo ""
	echo "##########################################"
	echo "Setting variable found in $control_file"
	echo "   This will overwrite any args set on the command line"
	echo "##########################################"
	echo ""
	source $control_file || exit 1
fi

###########################################
###### Override variables for tree ######## 
### data/methods if "-R,--rigor" is set ###
###########################################
if [[ ${rigor+x} ]]
then
	SET_RIGOR
fi

#######################
## set up some stuff ##
#######################

# outputs are held in:
if [ ! -d $store ] 
then
	mkdir -p $store || exit 1
fi
cd $store || exit 1

SETUP_OP_TMPDIR

export genome_dir=$store/genomes
export wd=$store/phylo_current
export run_notes=$store/run_notes.txt
export trans=$store/annots_nucls
export prots=$store/annots_prots
export annots=$store/annots_details

# internal repo programs
export ANI_genome_picking=$script_home/python_scripts/ANI_genome_picking.py
export OG_sco_filter=$script_home/python_scripts/OG_sco_filter.py

#load custom aliases...might get rid of
shopt -s expand_aliases
source $script_home/script_lib/bash_utils_and_aliases.sh

# if present, clean-up a file detailing the runtimes for each step 
if [ -f $store/timing ]
then
	rm $store/timing
fi

# need to be here to deal with changes in ANI_shortlist in control_file.user
#  will fix later with an ANI_shortlist_frac variable (in place of "3")
export ANI_shortlist_min_OGs=`expr $ANI_shortlist / 3`

echo "
##################################################
########### Declare MAIN_PIPE to run  ############
##################################################
"
MAIN_PIPE () {
	func_timing_start
	export ANI=false
	SET_UP_DIR_STRUCTURE
	if [[ ${genomes_provided+x} ]]
	then
		ANNOTATE_GENOMES $genome_dir
	fi
	# handle user inputting their own annotations
	if [[ ${annots_provided+x} ]]
	then
		echo "trying to move gene seqs"
		#move provided prots and trans to their respecive folders
		for I in $(ls $input_prots/)
		do
 			cp -L $input_prots/${I}   $prots/${I%.*}.faa || (echo "Failed to move $I to the working directory for some reason" && exit)
 		done
 		for I in $(ls $input_trans/)
		do
 			cp -L $input_trans/${I}   $trans/${I%.*}.fna || (echo "Failed to move $I to the working directory for some reason" && exit)
 		done
 	fi
	DEDUP_annot_trans $store $trans $prots 
	FIX_TRANS_NAMES $trans
	FIX_PROTS_NAMES $prots

	# --hmm-assign-dir: skip MASH-shortlisting/ORTHO_RUN/
	#   ANI_ORTHOFINDER_TO_ALL_SEQS entirely -- genes are instead assigned
	#   into a precomputed external orthogroup set (e.g. a megatree
	#   backbone's hmms_final/) via hmmsearch, then aligned from scratch.
	#   ANI=true so SCO_MIN_ALIGN counts SCO membership directly from
	#   alignment headers rather than a (nonexistent, since ORTHO_RUN never
	#   ran) Orthogroups.GeneCount.tsv.
	if [[ ${hmm_assign_dir+x} ]]
	then
		export ANI=true
		HMM_ASSIGN_FROM_EXTERNAL $hmm_assign_dir
	else
		# test if user input preannotated transcripts
	        #   or wants to use transcripts for the ANI subsetting
		if [ "$ANI_trans" = true ]
		then
			ANI_dataset=$trans
		elif [ "$ANI_genome" = true ]
		then
			ANI_dataset=$genome_dir
		else
			echo "PANIC: no dataset declared for ANI_species_shortlist to chew on"
			exit
		fi

		# find subset of genomes or transcripts that represents diversity of full set
		#   if number of sequence files is greater than the max number to send through orthofinder
		if [[ $(ls $ANI_dataset | wc -l)  -gt $ANI_shortlist ]]
		then
			export ANI=true
			#ANI script makes a prot directory from shortlist for orthofinder ($prots.shortlist)
			MASH_species_shortlist $ANI_dataset $ANI_shortlist $threads $prots $ANI_genome_picking
			#ANI_species_shortlist $ANI_dataset $ANI_shortlist $threads
			prots4ortho=${prots}.shortlist
			ORTHO_RUN $prots4ortho
			# find genes from full set for each OG (make HMM profile and search against all prots)
			ANI_ORTHOFINDER_TO_ALL_SEQS \
				$orthodir/Orthogroups/Orthogroups.GeneCount.tsv \
				$orthodir/MultipleSequenceAlignments \
				$wd/all_prots.nm.fa \
				$hmm_reps \
				$store/OG_alignmentsToHMM
			GET_OG_NAMES $wd/OG_names $wd/AlignmentsProts/

		else
			# this is broken now....need to update for MACSE
			prots4ortho=${prots}.fixed
			ORTHO_RUN ${prots4ortho}
			REALIGN_ORTHOGROUP_PROTS
			GET_OG_NAMES $wd/OG_names $orthodir/MultipleSequenceAlignments
		fi
	fi

	# trim protein sequences and also make a file for 
	TRIM $wd/AlignmentsProts "PROT" $wd/AlignmentsProts.trm.complete && touch $wd/AlignmentsProts.trm.complete
	# translate trimmed cols to ones to keep for PROT and CDS 
	#   could rewrite to only do the prot part here incase not doing CDS stuff
	GET_TRIMMED_COLS $wd/trimmed_columns 

	# identify single copy orthologs in protein alignments
	#  create files with OG names 
	if [[ "$relaxed" != false ]]
	then
			SCO_MIN_ALIGN $wd/AlignmentsProts.trm $min_frac_orthos
			#ALIGNMENT_STATS $wd/SCO_${min_frac_orthos}.align
	fi
	SCO_MIN_ALIGN $wd/AlignmentsProts.trm $(cat $store/all_input_list | wc -l)

	################################################
	# Run CDS workflow ####################
	##############################
	if [[ "$TREE_DATA" = "CDS" || "$TREE_DATA" = "BOTH" ]]
	then
		
		# backtranslate to CDS alignments then trim based on trimmed columns
		TRIMAL_backtrans $wd $wd/AlignmentsProts $wd/all_trans.nm.fa $wd/AlignmentsCDS $wd/OG_names $wd/SequencesCDS
		TRIM_selectcols $wd/AlignmentsCDS "CDS" $wd/trimmed_columns $wd/AlignmentsCDS.trm.complete && touch $wd/AlignmentsCDS.trm.complete
		# fix names to only have assembly name
		CDS_rename $wd/AlignmentsCDS.trm
		# concatenate SCO alignments (only do SCO_$min_frac_orthos if relaxed != false)
		if [[ "$relaxed" != false ]]
		then
			cat_alignments \
				$wd/SCO_$min_frac_orthos \
				$wd/AlignmentsCDS.trm.nm \
				$wd/AlignmentsConcatenated \
				CDS
			ALIGNMENT_STATS $wd/SCO_${min_frac_orthos}.CDS.align
		fi
		if SCO_SET_OK strict
		then
			cat_alignments \
				$wd/SCO_strict \
				$wd/AlignmentsCDS.trm.nm \
				$wd/AlignmentsConcatenated \
				CDS \
			&& ALIGNMENT_STATS $wd/SCO_strict.CDS.align
		fi

		# Build ML Species Treeeeees
		if [[ " ${tree_method[*]} " =~ " fasttree " ]] || [[ " ${tree_method[*]} " =~ " iqtree " ]] || [[ " ${tree_method[*]} " =~ " raxml " ]]
		then
			for I in $wd/AlignmentsConcatenated/*.CDS.*.phy
			do
				#ALIGNMENT_STATS $wd/AlignmentsCDS.trm.nm/
				[ -f "$I" ] || continue
				if [[ "$(basename $I)" == SCO_strict.* ]] && ! SCO_SET_OK strict
				then
					continue
				fi
				TREE_BUILD $wd/SpeciesTree/ $I $threads "CDS"
			done

			# Not really useful, will probably remove (sort of redundant)
			if [ ! $ANI = true ]
			then
				NONE
				# at the moment it doesnt make sense to make trees from OF if using ANI
				# (only a shortlist genomes will be in the tree)
				#orthofinderGENE2SPECIES_TREE
			fi
		fi
	fi	


	#######################################################
	# Run Prot workflow ################
	######################
	if [[ "$TREE_DATA" = "PROT" || "$TREE_DATA" = "BOTH" ]]
	then
		echo "
		##########################################
		### Running Protein specific  workflow ###
		##########################################
		"
		prot_rename $wd/AlignmentsProts.trm
		if [[ "$relaxed" != false ]]
		then
			echo "$wd/SCO_$min_frac_orthos"
			cat_alignments \
				$wd/SCO_$min_frac_orthos \
				$wd/AlignmentsProts.trm.nm \
				$wd/AlignmentsConcatenated \
				PROT
			ALIGNMENT_STATS $wd/SCO_${min_frac_orthos}.PROT.align
		fi
		ALIGNMENT_STATS $wd/AlignmentsProts.trm.nm
		if SCO_SET_OK strict
		then
			cat_alignments \
				$wd/SCO_strict \
				$wd/AlignmentsProts.trm.nm \
				$wd/AlignmentsConcatenated \
				PROT \
			&& ALIGNMENT_STATS $wd/SCO_strict.PROT.align
		fi
		for I in $wd/AlignmentsConcatenated/*.PROT.*.phy
		do
			[ -f "$I" ] || continue
			if [[ "$(basename $I)" == SCO_strict.* ]] && ! SCO_SET_OK strict
			then
				continue
			fi
			TREE_BUILD $wd/SpeciesTree/ $I $threads "PROT"
		done
	fi



	# runs Astral workflow on CDS, PROT, or BOTH
	if [[ " ${tree_method[*]} " =~ " astral " ]]
	then
		if [[ "$TREE_DATA" = "CDS" || "$TREE_DATA" = "BOTH" ]]
		then
			tree_data=CDS
			# build gene trees for all CDS alignments
			allGENE_TREEs $tree_data $wd/AlignmentsCDS.trm.nm $wd/${tree_data}_gene_trees

			# astral_allCDSGENE2SPECIES_TREE #Still not written (needs a different ASTRAL )
			
			# build ASTRAL tree from SCO_relaxed gene trees
			if [[ "$relaxed" != false ]]
			then
				astral_GENE2SPECIES_TREE $tree_data $wd/${tree_data}_gene_trees $wd/SCO_$min_frac_orthos
			fi

			# Build ASTRAL tree from SCO_strict
			if SCO_SET_OK strict
			then
				astral_GENE2SPECIES_TREE $tree_data $wd/${tree_data}_gene_trees $wd/SCO_strict
			fi
		fi
		if [[ "$TREE_DATA" = "PROT" || "$TREE_DATA" = "BOTH" ]]
		then
			tree_data=PROT
			# build gene trees for all CDS alignments
			allGENE_TREEs $tree_data $wd/AlignmentsProts.trm.nm $wd/${tree_data}_gene_trees 

			# astral_allCDSGENE2SPECIES_TREE #Still not written (needs a different ASTRAL )
			
			# build ASTRAL tree from SCO_relaxed gene trees
			if [[ "$relaxed" != false ]]
			then
				astral_GENE2SPECIES_TREE $tree_data $wd/${tree_data}_gene_trees $wd/SCO_$min_frac_orthos
			fi

			# Build ASTRAL tree from SCO_strict
			if SCO_SET_OK strict
			then
				astral_GENE2SPECIES_TREE $tree_data $wd/${tree_data}_gene_trees $wd/SCO_strict
			fi
		fi
	fi
	# clean up some files
	# need to make specific for PROT or CDS run
	WRAP_UP

	# if running tester script, compare trees to reference to make sure stuff worked
	if [[ $TESTER == "TESTER" ]]
	then
		TESTER_compare
	fi

}
##################################################
##################################################




#call pipe modules from script_lib/functions.sh via the MAIN_PIPE function declared above
MAIN_PIPE

if [ -f $store/SCO_strict.FAILED ]
then
	echo "
######################################################
WARNING: SCO_strict dataset FAILED -- $(cat $store/SCO_strict.FAILED | tr '\n' ' ')
Only SCO_relaxed trees were built. See $store/SCO_strict.FAILED for details.
######################################################
"
fi

echo "
######################################################
Weelll it finished.  Check $wd/FINAL_SPECIES_TREES/ for output
######################################################
Also check Alignment figures in the AlignmentsCDS.trm.nm.vis directory
Good luck! 
If you have an issues, please go to https://github.com/eamiddlebrook/OrthoPhyl and open an issue.

If used in a publication, please cite:
Earl A Middlebrook, Robab Katani, Jeanne M Fair 
OrthoPhyl - Streamlining large scale, orthology-based phylogenomic studies of bacteria at broad evolutionary scales
G3 Genes|Genomes|Genetics, 2024;, jkae119, https://doi.org/10.1093/g3journal/jkae119
"
