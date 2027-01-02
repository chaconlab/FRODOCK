#include <stdio.h>
#include <iostream>
#include <sstream>
#include <string>

#include <cli/CmdLine.h>
#include "libpdb/include/Macromolecule.h"
#include "libpdb/include/pdbIter.h"
#include <libtools/include/split.h>
#include "libtools/include/timer.h"
#include <libtools/include/checked_io.h>

using namespace TCLAP;
using namespace std;

char in_r1[256],in_r2[256],in_l1[256],in_l2[256],in_data[256],in_dataK[256+32], in_multiple[256],in_output[256];
bool in_mult=true;
bool in_number,in_fnat,in_sfnat,in_pdb, in_old;
int in_points;
int in_only;
void parseOptions(int argc, char** argv);

// Skips the 14-line preamble, the Nquery/Ntarget/Ncolumns counts and the
// 23-line column legend of a kpairs file. Returns the Ncolumns value (row count).
static int skip_kpairs_header(FILE *f)
{
	int dumpI;
	char line[70];
	for(int i=0;i<14;i++) {
		chacon::gets_exact( line, 70, f , "skip_kpairs_header");

	}
	sscanf(line,"#Nquery:     %d \n",&dumpI);
	chacon::gets_exact( line, 70, f , "skip_kpairs_header");
	sscanf(line,"#Ntarget:     %d \n",&dumpI);
	chacon::gets_exact( line, 70, f , "skip_kpairs_header");
	chacon::gets_exact( line, 70, f , "skip_kpairs_header");
	sscanf(line,"#Ncolumns:     %d \n",&dumpI);
	for(int i=0;i<23;i++) {
		chacon::gets_exact( line, 70, f , "skip_kpairs_header");
	}
	return dumpI;
}

// Splits a "chain:residue" field of a kpairs row. Returns false, with residue -1
// and chain "-", when the field does not have the three parts.
static bool parse_chain_residue(const string &field, string &chain, int &resnum)
{
	vector<string> chopping = split(field, ":");
	if (chopping.size()!=3) {
		resnum=-1;
		chain="-";
		return false;
	}
	resnum = atoi(chopping[1].c_str());
	chain = chopping[0];
	return true;
}

// Returns the index of the chain named chainName that holds residue resnum, or -1.
static int find_chain_of_residue(pdbIter *iter_ch, const char *chainName, int resnum)
{
	int sel_Ch=-1;
	Chain *ch;
	pdbIter *iter_res;
	Fragment *res1;
	for( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() )
	{
		ch = iter_ch->get_chain();
		if (strcmp(chainName,ch->getName())==0) {

			iter_res = new pdbIter( ch );

			//Bucle para recorrer residuos
			for ( iter_res->pos_fragment = 0; !iter_res->gend_fragment(); iter_res->next_fragment() )
			{
				res1 = ( Fragment * ) iter_res->get_fragment();
				if (resnum==res1->getIdNumber() ) {
					sel_Ch=iter_ch->pos_chain;
					break;
				}

			}
			delete iter_res;


		}
	}
	return sel_Ch;
}

// Flags whether the bound residue pOsB (chain chainB) of molecule 'row' lies in its
// 10 A (*PR) or 5 A (*PR5) interface, and records the unbound partner in CR5U when
// it is one of the 5 A contacts.
static void match_interface_contacts(int row, int pOsB, char chainB, int pOsU, char chainU,
		int **contact_R10, char **contact_R10C, int maxR10,
		int **contact_R5, char **contact_R5C, int maxR5,
		int **CR5U, char **CR5UC, bool *PR, bool *PR5)
{
	*PR=false;
	for(int i=0;i<maxR10;i++)
		if ((pOsB==contact_R10[row][i])
				&& (chainB==contact_R10C[row][i])
		) { *PR=true;

		break;}

	*PR5=false;
	for(int i=0;i<maxR5;i++)
		if ((pOsB==contact_R5[row][i])
				&& (chainB==contact_R5C[row][i])
		) {
			*PR5=true;
			CR5U[row][i]=pOsU;
			CR5UC[row][i]=chainU;

		}
}

// Adds one kpairs row to the condition lists of the bound (condsB, condsIB) and
// unbound (condsU, condsIU, condsUF) selections.
static void add_interface_conditions(bool PR, bool PR5, float distP, int sel_Ch, int sel_Ch2,
		int pOsB, int pOsU,
		Conditions *condsB, Conditions *condsU, Conditions *condsUF,
		Conditions *condsIB, Conditions *condsIU)
{
	// Every list gets its own Condition: a Conditions deletes the ones it holds, so a
	// Condition in two lists would be deleted twice.
	auto ca_condition = [](int ch, int pos) {
		Condition *c = new Condition(-1,-1,-1,-1,ch,ch,pos,pos,-1,-1);
		c->add(" CA ");
		return c;
	};

	if (PR)
		condsUF->add(new Condition(-1,-1,-1,-1,sel_Ch2,sel_Ch2,pOsU,pOsU,-1,-1)); // all atoms

	if ( (PR5 && distP<3.0) || distP<2.0 ) {

		condsB->add(ca_condition(sel_Ch,pOsB));
		condsU->add(ca_condition(sel_Ch2,pOsU));
	}
	if ( (PR5 && distP<3.0) || (PR && distP<2.0)) {

		condsIB->add(ca_condition(sel_Ch,pOsB));
		condsIU->add(ca_condition(sel_Ch2,pOsU));
	}
}

// Frees the two contact tables getInterface() returns (2 rows each).
static void free_interface(int **contact, char **contactC)
{
	for(int j=0;j<2;j++)
	{
		free(contact[j]);
		free(contactC[j]);
	}
	free(contact);
	free(contactC);
}

// Reads <in_data>_<letter>_ub.kpairs and fills the four condition lists of one
// molecule. row is 0 for the receptor and 1 for the ligand.
static void read_kpairs_conditions(char letter, int row, Macromolecule *boundMol, Macromolecule *unboundMol,
		int **contact_R10, char **contact_R10C, int maxR10,
		int **contact_R5, char **contact_R5C, int maxR5,
		int **CR5U, char **CR5UC, int *sel_Ch, int *sel_Ch2,
		Conditions *condsB, Conditions *condsU, Conditions *condsUF,
		Conditions *condsIB, Conditions *condsIU)
{
	FILE *f;
	pdbIter *iter_ch,*iter_ch2;
	int pOs, Seg, pOsB, pOsU, dumpI;
	float distP, dumpf1, dumpf2;
	char string1[10], string2[10], string3[2];
	string ChainB, ChainU;
	bool PR,PR5;

	sprintf( in_dataK, "%s_%c_ub.kpairs",in_data,letter);
	fprintf(stderr, " Open file '%s'\n", in_dataK);

	f=fopen(in_dataK,"rt");
	if ( f==NULL) {
		fprintf(stderr, "\n  Error->Cannot open file '%s'\n\n", in_dataK);
		exit(1);
	}

	iter_ch = new pdbIter( boundMol );
	iter_ch2 = new pdbIter( unboundMol );
	dumpI = skip_kpairs_header(f);

	for(int i=0;i<dumpI;i++) {

		chacon::scan_exact(fscanf(f,"%d %f %f %f %d %9s %9s %1s\n",&pOs, &distP, &dumpf1, &dumpf2,
				&Seg, string1, string2, string3), 8, "read_kpairs_conditions");

		if (parse_chain_residue(string1, ChainB, pOsB))
			*sel_Ch = find_chain_of_residue(iter_ch, ChainB.c_str(), pOsB);
		if (parse_chain_residue(string2, ChainU, pOsU))
			*sel_Ch2 = find_chain_of_residue(iter_ch2, ChainU.c_str(), pOsU);

		if (strcmp(string3,"@")==0) {

			match_interface_contacts(row, pOsB, ChainB[0], pOsU, ChainU[0],
					contact_R10, contact_R10C, maxR10,
					contact_R5, contact_R5C, maxR5,
					CR5U, CR5UC, &PR, &PR5);
			add_interface_conditions(PR, PR5, distP, *sel_Ch, *sel_Ch2, pOsB, pOsU,
					condsB, condsU, condsUF, condsIB, condsIU);
		}
	}
	fclose(f);
	delete iter_ch;
	delete iter_ch2;
}

// Superposes mob onto ref (best fit), applies the same transform to 'moved' and
// reports the RMSD before and after through the two stderr formats. Returns the
// minimum RMSD of the fit.
static float fit_and_report(Macromolecule *ref, Macromolecule *mob, Macromolecule *moved,
		float matrix4[4][4], const char *fmt_before, const char *fmt_after)
{
	float maxrms;
	M4Rot *op;
	fprintf(stderr, fmt_before, ref->rmsd(mob));
	maxrms=ref->minRmsd(mob, matrix4);
	op=new M4Rot(matrix4);
	moved->applyAtoms(op);
	fprintf(stderr, fmt_after, ref->rmsd(moved), maxrms);
	delete op;
	return maxrms;
}

// Counts the 5 A contacts of the reference (CR5U/CR5UC, maxR5 of them) that are
// present in the contact list contact_R/contact_RC (maxR entries).
static void count_fnat(int **contact_R, char **contact_RC, int maxR,
		int **CR5U, char **CR5UC, int maxR5, int *fnat, int *fnonnat)
{
	bool notFound;
	*fnat=*fnonnat=0;
	for(int j=0;j<maxR5;j++) {
		notFound=true;
		for(int i=0;i<maxR;i++) {
			if(        (contact_R[0][i]==CR5U[0][j])
					&& (contact_R[1][i]==CR5U[1][j])
					&& (contact_RC[0][i]==CR5UC[0][j])
					&& (contact_RC[1][i]==CR5UC[1][j]) ) {
				(*fnat)++;
				notFound=false;
				break;
			}
		}
		if(notFound) {
			(*fnonnat)++;
		}
	}
}

// Reads the solutions file, rotates and scores every pose of the ligand against the
// bound interface, and writes the evaluated solutions to in_output.
static void write_evaluated_solutions(Macromolecule *l1_ca, Macromolecule *l2_ca, Macromolecule *l2_ca_I,
		Macromolecule *r2_ca_I, Macromolecule *l2_ref, Macromolecule *r2_refF, Macromolecule *complexB,
		int **CR5U, char **CR5UC, int maxR5, float matrix4[4][4],
		Conditions *condsLU, Conditions *condsI_LU, Conditions *condsLUF)
{
	int npeaksTotal,initPeak=0;
	FILE *f,*f2;
	float output1,output2;
	float solution[7],*solution2;
	float euler[3],offset[3];
	Tcoor original_center, invert_original_center;
	int cont_sol,cont_real;
	float center[3];
	int fnat,fnonnat,maxR;
	int **contact_R;
	char **contact_RC;
	Htimer time_step, time_total;
	int rmsd_limit_I=4.0;
	int rmsd_limit_L=10.0;
	Macromolecule *listU[2];

	fprintf(stderr,"Reading %s\n", in_multiple);


	f=fopen(in_multiple,"rb");
	if ( f==NULL) {
		fprintf(stderr, "\n  Error->Cannot open file '%s'\n\n", in_multiple);
		exit(1);
	}

	chacon::read_exact(&npeaksTotal,  sizeof(int),  1, f, "write_evaluated_solutions");
	if (in_old) {chacon::read_exact(&center[0],  sizeof(float),  3, f, "write_evaluated_solutions");
	fprintf(stderr," Read  Lig center: %f %f %f Peaks %d\n", center[0],center[1],center[2], npeaksTotal);
	}
	if (npeaksTotal>in_points) {
		fprintf(stderr," Checking %d peaks\n", in_points);
		npeaksTotal=in_points;
	}




	l2_ref->geoCenter( original_center );
	invert_original_center[0] = original_center[0] * ( -1.0 );
	invert_original_center[1] = original_center[1] * ( -1.0 );
	invert_original_center[2] = original_center[2] * ( -1.0 );

	fprintf(stderr," Apply Lig center: %f %f %f\n",original_center[0],original_center[1],original_center[2]);


	l2_ref->moveAll( invert_original_center );
	Macromolecule *l2_ca_ref=l2_ref->select_cpy(condsLU); // do not use now
	Macromolecule *l2_ca_I_ref=l2_ref->select_cpy(condsI_LU);
	Macromolecule *l2_refF=l2_ref->select_cpy(condsLUF);
	Macromolecule *l2_dumpF=l2_ref->select_cpy(condsLUF);


	solution2=(float*)calloc(11*(size_t)npeaksTotal,sizeof(float)); // Fnat stays 0 where it is not computed


	for(cont_sol=initPeak,cont_real=0;cont_sol<npeaksTotal;cont_sol++)
	{
		time_total.restart();
		time_step.restart();

		if(in_mult)
		{
			chacon::read_exact(solution,sizeof(float),7,f, "write_evaluated_solutions");

			euler[0]=solution[0]*(3.1415297/180.0);
			euler[1]=solution[1]*(3.1415297/180.0);
			euler[2]=solution[2]*(3.1415297/180.0);
			offset[0]=solution[3];//+0.5;
			offset[1]=solution[4];//+0.5;
			offset[2]=solution[5];//+0.5;

			M4Rot *m4rot =new M4Rot(euler, 0,offset);
			l2_ca ->applyAtoms(m4rot,l2_ca_ref);
			l2_ca_I->applyAtoms(m4rot,l2_ca_I_ref);



			listU[0]=r2_ca_I;listU[1]=l2_ca_I;
			Macromolecule *complexU= new Macromolecule(listU,2);


			for(int i=0;i<7;i++)
				solution2[i+(cont_real*11)]=solution[i];
			output1=l1_ca->rmsd(l2_ca);;
			solution2[7+(cont_real*11)]=output1;
			output2=complexB->minRmsd(complexU,matrix4);
			solution2[8+(cont_real*11)]=output2;


			// FNAT calculation
			if( in_fnat || (in_sfnat && (output1<rmsd_limit_L || output2<rmsd_limit_I))	)
			{

				l2_dumpF ->applyAtoms(m4rot,l2_refF);
				contact_R =r2_refF->getInterface( l2_dumpF, 5.0 ,&maxR, &contact_RC, false );

				count_fnat(contact_R, contact_RC, maxR, CR5U, CR5UC, maxR5, &fnat, &fnonnat);

				free_interface(contact_R, contact_RC);
				solution2[9+(cont_real*11)]=(float) fnat/(maxR5*1.0);
				solution2[10+(cont_real*11)]=(float)fnonnat/(maxR5*1.0);
			}

			//
			delete m4rot;
			delete(complexU);
		}
		cont_real++;


	}




	fclose(f);



	fprintf(stderr, " Saving %s file\n\n", in_output);

	f2=fopen(in_output,"wt");
	if ( f2==NULL) {
		fprintf(stderr, "\n  Error->Cannot open file '%s'\n\n", in_output);
		exit(1);
	}
	fwrite(&cont_real,sizeof(int),1,f2);
	if (in_old) fwrite(&center[0],  sizeof(float),  3, f2);
	fwrite(solution2,sizeof(float),11*cont_real,f2);
	fclose(f2);

	free(solution2);
	delete l2_ca_ref;
	delete l2_ca_I_ref;
	delete l2_refF;
	delete l2_dumpF;
}

int main(int argc, char *argv[])
{
	float matrix4[4][4], MAXRL, MAXRR;
	int sel_Ch, sel_Ch2;
	Macromolecule *listB[2];
	int **contact_R10, **contact_R5, **CR5U, maxR10, maxR5;
	char **contact_R10C, **contact_R5C, **CR5UC ;
	int **contact_R, maxR, fnat, fnonnat;
	char **contact_RC;
	Conditions *condsRB, *condsRU, *condsRUF, *condsI_RB, *condsI_RU;
	Conditions *condsLB, *condsLU, *condsLUF, *condsI_LB, *condsI_LU;
	strcpy(in_multiple,"");

	//CALCULO DE CHOQUES


	//Fnat selectivo
	init_aminoacids(Rosseta,pdb);
	parseOptions(argc,argv);

	Macromolecule *r1=new Macromolecule();
	r1->readPDB(in_r1);
	r1->delete_hydrogens();
	fprintf(stderr,"Read R bound: %s\n",in_r1);

	Macromolecule *r2=new Macromolecule();
	r2->readPDB(in_r2);
	r2->delete_hydrogens();
	fprintf(stderr,"Read R unbound: %s\n",in_r2);

	Macromolecule *l1=new Macromolecule();
	l1->readPDB(in_l1);
	l1->delete_hydrogens();
	fprintf(stderr,"Read L bound: %s\n",in_l1);

	Macromolecule *l2=new Macromolecule();
	l2->readPDB(in_l2);
	l2->delete_hydrogens();
	fprintf(stderr,"Read L unbound: %s\n",in_l2);
	Macromolecule *l2_ref= new Macromolecule(l2);

	contact_R10=r1->getInterface( l1, 10.0 ,&maxR10, &contact_R10C, false );
	contact_R5 =r1->getInterface( l1, 5.0 ,&maxR5,  &contact_R5C, false );

	CR5U=(int**)malloc(sizeof(int*)*2);
	for(int j=0;j<2;j++)
		CR5U[j]=(int*)malloc(sizeof(int)* maxR5);

	CR5UC=(char**)malloc(sizeof(char*)*2);
	for(int j=0;j<2;j++)
		CR5UC[j]=(char*)calloc(maxR5,sizeof(char)); // contacts without a pair match no chain

	for(int j=0;j<2;j++)
		for(int i=0;i<maxR5;i++)
			CR5U[j][i]=-1;


	// RECEPTORS BOUND AND UNBOUND
	condsRB= new Conditions();
	condsRU= new Conditions();
	condsRUF= new Conditions();
	condsI_RB= new Conditions();
	condsI_RU= new Conditions();

	read_kpairs_conditions('r', 0, r1, r2, contact_R10, contact_R10C, maxR10,
			contact_R5, contact_R5C, maxR5, CR5U, CR5UC, &sel_Ch, &sel_Ch2,
			condsRB, condsRU, condsRUF, condsI_RB, condsI_RU);

	Macromolecule *r1_ca=r1->select_cpy(condsRB);
	Macromolecule *r2_ca=r2->select_cpy(condsRU);
	Macromolecule *r2_ca_ref=r2->select_cpy(condsRU);
	Macromolecule *r2_refF=r2->select_cpy(condsRUF);
	//

	Macromolecule *r2_ca_dump=r2->select_cpy(condsRU);

	MAXRR=fit_and_report(r1_ca, r2_ca, r2_ca_dump, matrix4,
			" Receptor Bound-Unbound %f ", " Fitted   %f %f\n");

	if (in_pdb) {
		r2_ca_ref->writePDB("unbound_recept.pdb");
		r1_ca->writePDB("bound_recept.pdb");
	}


	Macromolecule *r1_ca_I=r1->select_cpy(condsI_RB);
	Macromolecule *r2_ca_I=r2->select_cpy(condsI_RU);
	Macromolecule *r2_ca_I_ref=r2->select_cpy(condsI_RU);

	MAXRR=fit_and_report(r1_ca_I, r2_ca_I, r2_ca_I_ref, matrix4,
			" Interface R-  %f ", " Fitted   %f %f\n");

	if (in_pdb) {
		r2_ca_I->writePDB("Uinter_recept.pdb");
		r2_ca_I_ref->writePDB("Uinter_receptRef.pdb");
		r1_ca_I->writePDB("Binter_recept.pdb");
	}


	// LIGANDS BOUND AND UNBOUND
	condsLB= new Conditions();
	condsLU= new Conditions();
	condsLUF= new Conditions();
	condsI_LB= new Conditions();
	condsI_LU= new Conditions();

	read_kpairs_conditions('l', 1, l1, l2, contact_R10, contact_R10C, maxR10,
			contact_R5, contact_R5C, maxR5, CR5U, CR5UC, &sel_Ch, &sel_Ch2,
			condsLB, condsLU, condsLUF, condsI_LB, condsI_LU);

	Macromolecule *l1_ca=l1->select_cpy(condsLB);
	Macromolecule *l2_ca=l2->select_cpy(condsLU);

	Macromolecule *l2_ca_dump=l2->select_cpy(condsLU); // do not use now

	MAXRL=fit_and_report(l1_ca, l2_ca, l2_ca_dump, matrix4,
			" Ligand Bound-Unbound %f", " Fitted   %f %f\n");
	if (in_pdb) {
		l1_ca->writePDB("bound_ligand.pdb");
		l2_ca->writePDB("unbound_ligand.pdb");
	}


	Macromolecule *l1_ca_I=l1->select_cpy(condsI_LB);
	Macromolecule *l2_ca_I=l2->select_cpy(condsI_LU);
	Macromolecule *l2_ca_I_dump=l2->select_cpy(condsI_LU);

	MAXRL=fit_and_report(l1_ca_I, l2_ca_I, l2_ca_I_dump, matrix4,
			" Interface L  %f ", " Fitted   %f %f\n");
	if (in_pdb) {
		l2_ca_I->writePDB("Uinter_ligand.pdb");
		l2_ca_I_dump->writePDB("Uinter_ligandref.pdb");
	}
	//




	listB[0]=r1_ca_I;listB[1]=l1_ca_I;
	Macromolecule *complexB= new Macromolecule(listB,2);


	listB[0]=r2_ca_I_ref;listB[1]=l2_ca_I_dump;
	Macromolecule *complexU= new Macromolecule(listB,2);

	if (in_pdb) {
		complexU->writePDB("unbound_interface.pdb");
		complexB->writePDB("bound_interface.pdb");
	}

	fprintf(stderr," Interface  %f ", complexB->minRmsd(complexU,matrix4));
	M4Rot *matrix4_op=new M4Rot(matrix4);
	complexU->applyAtoms(matrix4_op);
	fprintf(stderr," Fitted %f\n", complexB->rmsd(complexU));
	if (in_pdb) {
		complexU->writePDB("unbound_interface_fitted.pdb");
	}
	delete complexU;
	delete matrix4_op;

	// FNAT
	contact_R =r2->getInterface( l2_ref, 5.0 ,&maxR, &contact_RC, false );
	count_fnat(contact_R, contact_RC, maxR, CR5U, CR5UC, maxR5, &fnat, &fnonnat);
	free_interface(contact_R, contact_RC);

	fprintf(stderr," %s Max Rmsd R %f L %f Fnat %f Fnonat %f #contacts %d\n",
			in_data + strlen(in_data) - 4, MAXRR, MAXRL, (float) fnat/(maxR5*1.0), fnonnat/(maxR5*1.0), maxR5 );


	if(in_mult)
	{
		write_evaluated_solutions(l1_ca, l2_ca, l2_ca_I, r2_ca_I, l2_ref, r2_refF, complexB,
				CR5U, CR5UC, maxR5, matrix4, condsLU, condsI_LU, condsLUF);
	}

	else {

		fprintf(stderr, "\n  Pending '\n");
		exit(1);

	}

	// Everything below was read, selected (select_cpy copies) or built for this run
	delete complexB;
	Macromolecule *mols[] = { r1, r2, l1, l2, l2_ref,
		r1_ca, r2_ca, r2_ca_ref, r2_refF, r2_ca_dump, r1_ca_I, r2_ca_I, r2_ca_I_ref,
		l1_ca, l2_ca, l2_ca_dump, l1_ca_I, l2_ca_I, l2_ca_I_dump };
	for(Macromolecule *m : mols)
		delete m;
	Conditions *conds[] = { condsRB, condsRU, condsRUF, condsI_RB, condsI_RU,
		condsLB, condsLU, condsLUF, condsI_LB, condsI_LU };
	for(Conditions *c : conds)
		delete c;
	free_interface(contact_R10, contact_R10C);
	free_interface(contact_R5, contact_R5C);
	for(int j=0;j<2;j++)
	{
		free(CR5U[j]);
		free(CR5UC[j]);
	}
	free(CR5U);
	free(CR5UC);
	return 0;
}

void parseOptions(int argc, char** argv)
{
	string temp;
	chacon::CmdLine cmd("frodockcheck", "FRODOCK: docking solutions compared with the bound complex", "2.1" );

	try {
		//
		// Define required arguments no labeled
		//
		UnlabeledValueArg<string> receptB("boundReceptor","bound receptor pdb file", true, "default","boundReceptor");
		cmd.add( receptB );

		UnlabeledValueArg<string> receptU("unboundReceptor","unbound receptor pdb file", true, "default","unboundReceptor");
		cmd.add( receptU );

		UnlabeledValueArg<string> ligandB("boundLigand","bound ligand pdb file", true, "default","boundLigand");
		cmd.add( ligandB );

		UnlabeledValueArg<string> ligandU("unboundLigand","unbound ligand pdb file", true, "default","unboundLigand");
		cmd.add( ligandU );

		UnlabeledValueArg<string> data("Kdata","Kpair data input file", true, "default","data");
		cmd.add( data );

		ValueArg < string > multiple( "", "solutions", "data solutions file", false, "solutions.dat", "string" );
		cmd.add( multiple );

		ValueArg < string > output( "", "output", "binary output file (default: tcheck.dat)", false, "tcheck.dat", "string" );
		cmd.add( output );

		ValueArg < int > nump( "n", "npoints", "Maximum number of points considered.", false, 10000, "int" );
		cmd.add( nump );

		SwitchArg fnat( "f", "fnat", "Enable full fnat computation", false );
		cmd.add( fnat );

		SwitchArg sfnat( "s", "sfnat", "Disable selective computation of fnat ", true );
		cmd.add( sfnat );

		SwitchArg savep( "p", "savepdb", "savepdbs", true );
		cmd.add( savep );


		SwitchArg old( "", "old", "Old format", false );
		cmd.add( old );


		// Parse the command line.
		cmd.parse(argc,argv);

		strcpy(in_r1,((temp=receptB.getValue()).c_str()));
		strcpy(in_r2,((temp=receptU.getValue()).c_str()));
		strcpy(in_l1,((temp=ligandB.getValue()).c_str()));
		strcpy(in_l2,((temp=ligandU.getValue()).c_str()));
		strcpy(in_data,((temp=data.getValue()).c_str()));


		strcpy(in_output,((temp=output.getValue()).c_str()));

		if(multiple.isSet())
		{
			in_mult=true;
			strcpy(in_multiple,((temp=multiple.getValue()).c_str()));
		}
		else
			in_mult=false;




		if(sfnat.isSet()) in_sfnat=false;
		else in_sfnat=true;

		if(fnat.isSet()) { in_fnat=true; }
		else in_fnat=false;

		if (in_sfnat) fprintf(stderr," Fnat computation RMSD<10 or RMSDi<4.0 on\n");
		if (in_fnat)  fprintf(stderr," Full Fnat computation on\n");
		else fprintf(stderr,"  Full fnat computation off\n");

		in_pdb=savep.getValue();
		in_points=nump.getValue();


		if(old.isSet()) in_old=false;
		else in_old=true;


	} catch ( ArgException& e )
	{
		cout << "  Error->" << e.error() << " " << e.argId() << endl;
	}

}
