
#include <iostream>
#include <stdio.h>
#include <stdlib.h>
#include <list>

#include <cli/CmdLine.h>
#include <libpdb/include/Macromolecule.h>
#include <libpdb/include/pdbIter.h>
#include <libtools/include/timer.h>
#include <libtools/include/Io.h>



using namespace TCLAP;

// Computes the Gaussian weights profile from inter-atomic distances between "mol" and "mol2"
// allocating profile memory if (*p_profile==NULL).
// Weights are computed according to ec.(7) from: w= exp(-(d^2)/c ) --> c=5A (for big motions)
// Damm & Carlson. "Gaussian-Weighted RMSD Superposition of Proteins: A Structural
// Comparison for Flexible Proteins and Predicted Protein Structures".
// Biophysical Journal. Volume 90, Issue 12, 15 June 2006, Pages 4558-4573

#define PATH_LEN 4352 // a path (PATH_MAX, 4096) and some text

// Reads the first chain of the mobile PDB (mol2): sets ri/rf to its Nt/Ct residue numbers,
// shifted by resOffset, and returns the chain name.
static char find_mobile_chain_range( Macromolecule *mol2, int resOffset, int &ri, int &rf )
{
	Chain *ch; // Mon(7/1/2016): See below...
	ri = -1; // All residues by default
	rf = -1; // All residues by default

	// Get loop limits and chain id from first model in Multi-PDB (Mobile)
	Condition *firstmolec; // First molecule conditions
	firstmolec = new Condition(0,0,-1,-1,-1,-1,-1,-1,-1,-1); // First loop selection
	Conditions *firstmolec2= new Conditions();
	firstmolec2->add(firstmolec);
	Macromolecule *molec0;
	molec0 = mol2->select_cpy(firstmolec2);
	delete firstmolec2; // also deletes firstmolec
	pdbIter *iter_molec = new pdbIter(molec0);
	// Segment *seg;
	iter_molec->pos_chain=0;
	ch = iter_molec->get_chain();
	pdbIter *iter_chain = new pdbIter(ch);
	iter_chain->pos_fragment=0;
	ri = (iter_chain->get_fragment())->getIdNumber(); // get Nt anchor residue number (PDB)
	iter_chain->pos_fragment=iter_chain->num_fragment()-1;
	rf = (iter_chain->get_fragment())->getIdNumber(); // get Ct anchor residue number (PDB), i.e. the last that moves...
	// Chain *ch; // Mon(7/1/2016): Compilers (intel and gcc) say this is not declared within scope... Odd???
	iter_molec->pos_chain = 0;
	ch = iter_molec->get_chain();
	char chain = ch->getName()[0];
	delete iter_chain;
	delete iter_molec;
	delete molec0; // a copy (select_cpy); ch is not used past this point
	ri += resOffset;
	rf -= resOffset;
	fprintf(stderr, "> Considered chain \"%c\" goes from residue %d (Nt) to %d (Ct), including an index offset of %d.\n", chain, ri, rf, resOffset );
	return chain;
}

// Returns the internal index of the chain named 'chain' in the reference PDB, or -1.
static int find_reference_chain( Macromolecule *mol, char chain, const char *file_ref )
{
	int ichain = -1; // All chains by default
	Chain *ch;
	// Get chain index (internal) for Reference PDB
	pdbIter *iter_mol = new pdbIter(mol);
	for( iter_mol->pos_chain = 0; !iter_mol->gend_chain(); iter_mol->next_chain() ) // screen chains
	{
		ch=iter_mol->get_chain();
		if(ch->getName()[0] == chain)
		{
			ichain = iter_mol->pos_chain; // chain internal index
			break;
		}
	}
	delete iter_mol;
	if(ichain < 0) // Some checking...
	{
		fprintf(stderr,"> Sorry, chain \"%c\" not found in %s (reference PDB)! Using all chains!\n",chain,file_ref);
	}
	// Note: chain index "0" is assumed for Mobile PDB
	return ichain;
}

// Atomic selection of residues ri..rf of chain ichain, restricted to C alpha / P (calpha)
// and/or backbone atoms (bbone).
static Conditions *build_atom_selection( bool calpha, bool bbone, int ichain, int ri, int rf )
{
	Condition *calpha_c= new Condition(-1,-1,ichain,ichain,-1,-1,ri,rf,-1,-1); // Mon (9/4/2018): Bug, we must select by chain, not segment.
	if( calpha )
	{
		calpha_c->add(" CA ");
		calpha_c->add(" P  ");
	}
	if( bbone )
	{
		calpha_c->add(" N  ");
		calpha_c->add(" CA ");
		calpha_c->add(" C  ");
		calpha_c->add(" O  ");
	}
	Conditions *calpha2= new Conditions();
	calpha2->add(calpha_c);
	return calpha2;
}

// Iterative Gaussian-weighted superposition (Damm & Carlson). The weights come from the
// selections sel1/sel2 (the whole molecules when no CA/BB selection is set) and the
// transformation is applied to mol2. Prints the result and returns the final full-atom RMSD.
static float gaussian_superposition( Macromolecule *mol, Macromolecule *mol2, Macromolecule *sel1, Macromolecule *sel2,
		bool aln, bool *maskmol, bool *maskmol2, double c, float matrix4[4][4] )
{
	int imax = 1000; // maximum number of iterations
	int iter=0;
	double *prof_wrmsd=NULL;
	float conv = 1e-6; // convergence criteria
	float delta = 1e6;
	float score_old = 1e6;
	float score = 1e6; // the first delta was computed from an unset score
	double sum_w=0.0;
	int num_atoms,num_res;
	float rmsd_f;
	M4Rot *matrix4_op;

	// Initial alignment (minRMSD) (computed with selection, but applied to full model)
	matrix4_op=new M4Rot(matrix4);
	mol2->applyAtoms(matrix4_op); // superpose full-atom
	delete matrix4_op;

	num_atoms = sel1->get_num_atoms();
	num_res = sel1->get_num_fragments();

	// Iterate until convergence
	for(iter=0; iter<imax && delta>conv; iter++)
	{
		score_old = score;
		if(aln)
		{
			sel1->gaussian_weight(sel2,&prof_wrmsd,maskmol,maskmol2,c);
			score = sel1->minWRmsd(sel2,matrix4,prof_wrmsd,maskmol,maskmol2); // computing transformation
		}
		else
		{
			sel1->gaussian_weight(sel2,&prof_wrmsd,c);
			score = sel1->minWRmsd(sel2,matrix4,prof_wrmsd); // computing transformation
		}
		matrix4_op = new M4Rot(matrix4);
		mol2->applyAtoms(matrix4_op);
		delete matrix4_op;
		delta = fabs(score_old - score);
	}
	if(aln)
		rmsd_f = mol->rmsd(mol2,maskmol,maskmol2);
	else
		rmsd_f = mol->rmsd(mol2);

	for(int i=0; i < num_atoms; i++)
		sum_w += prof_wrmsd[i];
	printf(" final %.4f  wrmsd= %f  %%Matching: atoms= %.2f  res= %.2f  iter= %d  C= %.1f\n",rmsd_f,score,100*(sum_w/num_atoms),100*(sum_w/num_res),iter,c);
	free(prof_wrmsd);
	return rmsd_f;
}

// Writes the inter-residue distance profile(s) to file fname: 'prof' before alignment and,
// when moved is true, 'prof2' after it. Frees both profiles.
static void write_dist_profiles( Macromolecule *mol, double *prof, double *prof2, bool moved, const char *fname )
{
	FILE *f_prof;
	if((f_prof=fopen(fname,"w"))==NULL)
	{
		fprintf(stderr, "\n Error opening file: %s\n\n",fname);
		exit(1);
	}

	pdbIter *it = new pdbIter(mol,false); // without SMol
	int num_res = it->num_fragment();
	delete it;
	if(moved)
	{
		fprintf(f_prof,"# Res  Before[A]   After[A]\n");
		for(int i=0; i < num_res; i++)
			fprintf(f_prof,"%5d %10f %10f\n",i+1,prof[i],prof2[i]);
		free(prof2);
	}
	else
	{
		fprintf(f_prof,"# Res  Before[A]\n");
		for(int i=0; i < num_res; i++)
			fprintf(f_prof,"%5d %10f\n",i+1,prof[i]);
	}
	fclose(f_prof);
	printf(">> Distance profile(s) saved in %s\n", fname);
	free(prof);
}

int main(int argc, char *argv[])
{

	chacon::CmdLine cmd("rmsd", "RMSD between PDB structures", "1.04" );
	char file_ref[PATH_LEN]; // pdb input reference
	char file_mob[PATH_LEN]; // pdb input
	char file_out[PATH_LEN]; // pdb output
	char file_aln[PATH_LEN]; // Sequence alignment file name
	char dist_profiles[] = "dist_profiles.txt";
	float matrix4[4][4];
	std::string temp;
	int aln_level = 2; // Clustal alignment level  (1, 2 or 3 to match *, *: or *:. ,respectively)
	bool *maskres=NULL,*maskres2=NULL;
	bool *maskmol=NULL, *maskmol2=NULL;
	int nmatch,nali1,nali2;
	double *prof=NULL; // Distance profile before alignment
	double *prof2=NULL; // Distance profile after alignment

	for(int i=0; i < 4; i++)
		for(int j=0; j < 4; j++)
			    matrix4[i][j]=0;



	try {
		//
		// Define required arguments no labeled
		//
		UnlabeledValueArg<std::string> pdb_ref("ref_pdb","reference pdb file", true, "default","pdb");
		cmd.add( pdb_ref );

		UnlabeledValueArg<std::string> pdb_mob("mob_pdb","mobile pdb file", true, "default","pdb");
		cmd.add( pdb_mob );

		// optional arguments

		SwitchArg Dist("","dist", "Compute the inter-residue distance profiles (averaged over residue atoms) before and after alignment: dist_profiles.txt", false);
		cmd.add( Dist );

		ValueArg<int> AlnLevel("","aln_level", "Clustal alignment level (1, 2 or 3 to match *, *: or *:. ,respectively) (default=2)",false,2,"int");
		cmd.add( AlnLevel );

	    ValueArg<std::string> AlnFile("a","aln_file", "Clustal's \".aln\" file defining alingment between initial and target atomic structures.\n",false,"alnstring","string");
	    cmd.add( AlnFile );

		ValueArg<double> gauss_c("C","gauss_c", "Gaussian width (default=20)",false,20.0,"double");
		cmd.add( gauss_c );

		SwitchArg gauss("g","gauss", "Gaussian-weighted RMSD superposition", false);
		cmd.add( gauss );

		SwitchArg RemoveH("", "noH","Removing Hydrogen atoms from output files and computations.", false);
		cmd.add( RemoveH );

		SwitchArg BBone("b","bb", "only BackBone atoms (N,CA,C,O) in proteins", false);
		cmd.add( BBone );

		SwitchArg CAlpha("c","calpha", "only C alpha in proteins or P in nucleic acids", false);
		cmd.add( CAlpha );

		ValueArg<std::string> pdb_moved("o","output","output pdb file (mobile onto reference)",false,"","string");
		cmd.add(pdb_moved);

		ValueArg<char> Chain("","chain", "Chain ID (default=first chain of reference PDB)",false,1,"int");
		cmd.add( Chain );

		ValueArg<int> ResOffset("","res_offset", "Residue index offset (default=0)",false,0,"int");
		cmd.add( ResOffset );

		// Parse the command line.
		cmd.parse(argc,argv);

		init_aminoacids(Rosseta,pdb);
		// reading pdb
		Macromolecule *mol=new Macromolecule("pdb");
		Macromolecule *mol2=new Macromolecule("pdb2");
		Macromolecule *sel1, *sel2; // compared selections: CA/BB of both molecules, or the whole molecules

		// silly transformation from string to char
		strcpy(file_ref,((temp=pdb_ref.getValue()).c_str()));
		strcpy(file_mob,((temp=pdb_mob.getValue()).c_str()));
		mol->readPDB(file_ref);
		mol2->readPDB(file_mob);

		// Removeing Hydrogens
		if(RemoveH.isSet())
		{
			mol->delete_hydrogens(); // Remove Hydrogens
			mol2->delete_hydrogens(); // Remove Hydrogens
		}

		int ri,rf; // residue range (All residues by default)
		char chain = find_mobile_chain_range( mol2, ResOffset.getValue(), ri, rf );

		// Get chain index (internal) for Reference PDB
		int ichain = find_reference_chain( mol, chain, file_ref ); // All chains by default

		Conditions *calpha2 = build_atom_selection( CAlpha.isSet(), BBone.isSet(), ichain, ri, rf );

		if(AlnFile.isSet())
		{
			strcpy(file_aln,((temp=AlnFile.getValue()).c_str())); // Gets Alignment file name
			aln_level = AlnLevel.getValue();

			printf( "%s> Reading Clustal's sequence alignment from: %s\n","",file_aln);
			read_aln(file_aln, &maskres, &nali1, &maskres2, &nali2, &nmatch, aln_level);
			printf( "%s> %d residues matched!  nali1= %d  nali2= %d\n","",nmatch,nali1,nali2);
		}

		// only selection is considered
		float rmsd_i,rmsd_f;
		sel1=mol;
		sel2=mol2;
		if( CAlpha.isSet() || BBone.isSet() )
		{
			sel1=mol->select(calpha2);
			sel2=mol2->select(calpha2);
		}

		if(AlnFile.isSet())
		{
			maskmol = sel1->maskres2maskatom(maskres);
			maskmol2 = sel2->maskres2maskatom(maskres2);
			rmsd_i = sel1->rmsd(sel2,maskmol,maskmol2);
		}
		else
			rmsd_i = sel1->rmsd(sel2);

		if(pdb_moved.isSet() || gauss.isSet())
			if(AlnFile.isSet())
				rmsd_f = sel1->minRmsd(sel2,matrix4,maskmol,maskmol2);
			else
				rmsd_f = sel1->minRmsd(sel2,matrix4);
		else
			if(AlnFile.isSet())
			{
				rmsd_f = sel1->minRmsd(sel2,matrix4,maskmol,maskmol2); // A different function (without matrix4 computation) should be made...
			}
			else
				rmsd_f = sel1->minRmsd(sel2);

		printf("RMSD: init. %.4f ",rmsd_i);

		printf("\n");
		for(int i=0; i < 4; i++) {
			for(int j=0; j < 4; j++)
		    printf("%6.3f ", matrix4[i][j]);
			printf("\n");

		}


		if(Dist.isSet())
			sel1->dist_profile(sel2,&prof,maskmol,maskmol2);

		if(gauss.isSet()) // YES-Gauss
			rmsd_f = gaussian_superposition( mol, mol2, sel1, sel2, AlnFile.isSet(), maskmol, maskmol2, gauss_c.getValue(), matrix4 );
		else
			printf(" final %.4f\n",rmsd_f);


		if(pdb_moved.isSet())
		{
			if(!gauss.isSet()) // NO-Gauss (with Gauss, transformation was already applied)
			{
				M4Rot *matrix4_op=new M4Rot(matrix4);
				mol2->applyAtoms(matrix4_op); // superpose full-atom
				delete matrix4_op;
			}

			if(Dist.isSet())
				sel1->dist_profile(sel2,&prof2,maskmol,maskmol2);

			strcpy(file_out,((temp=pdb_moved.getValue()).c_str()));
			mol2->writePDB(file_out);
			printf(">> Saved in %s\n", file_out);
		}

		if(Dist.isSet())
			write_dist_profiles( sel1, prof, prof2, pdb_moved.isSet(), dist_profiles );

		// sel1/sel2 are either the molecules themselves or selections sharing their atoms
		if(sel1 != mol)
			delete_selection(sel1);
		if(sel2 != mol2)
			delete_selection(sel2);
		delete calpha2;
		delete mol;
		delete mol2;
		free(maskmol);
		free(maskmol2);
		free(maskres);
		free(maskres2);

		// END
	}
	catch ( ArgException& e )
	{
		std::cout << "  Error->" << e.error() << " " << e.argId() << std::endl;
	}
}

