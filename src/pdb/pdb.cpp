/***************************************************************************
                          main.cpp  -  description
                             -------------------
    begin                : Wed Sep 22 18:08:48 CEST 2004
    copyright            : (C) 2004 by Jose Ignacio Garzon
    email                :
 ***************************************************************************/

/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/

#ifdef HAVE_CONFIG_H
#include <vector>
#include <config.h>
#endif


#include <stdlib.h>
#include <libpdb/include/Macromolecule.h>
#include <libtools/include/timer.h>
#include <libpdb/include/pdbIter.h>
#include <cmath>
#include <libpdb/include/SS_DISICL.h>
#include <string.h>


#include <cli/CmdLine.h>
using namespace TCLAP;
using namespace std;

#define PATH_LEN 4352 // a path (PATH_MAX, 4096) and some text
char input_pdb[PATH_LEN],output_pdb[PATH_LEN], base_name[PATH_LEN], out_file[PATH_LEN];
float euler[3],offset[3];
int euler_convention;
bool only_back,only_ca,in_origin,in_rnumb,in_hy, in_wat, in_name=false, in_dihe, in_nma=false;
char in_chain, in_res[30]={};
float in_lsms;

// Format index (0 pdb, 1 mol2, 2 sdf) of a file name extension; 0 when unknown.
static int format_of_extension( const char *ext )
{
	int type=0;
	if(ext!=NULL)
	{
		if((pdb_strcasecmp(ext,".pdb")==0)||(pdb_strcasecmp(ext,".ent")==0))
		{
			type=0;
		}
		if(pdb_strcasecmp(ext,".mol2")==0)
		{
			type=1;
		}
		if(pdb_strcasecmp(ext,".sdf")==0)
		{
			type=2;
		}
	}
	return type;
}

// Reports the input format found from the extension ext_in.
static void report_input_format( int type_in, const char *ext_in )
{
	switch(type_in)
	{
	case 0:
		fprintf(stdout,"emt_pdb>\nemt_pdb> Reading molecule in PDB format\n");
		break;
	case 1:
		fprintf(stdout,"emt_pdb>\nemt_pdb> Reading molecule in mol2 format\n");
		break;
	case 2:
		fprintf(stdout,"emt_pdb>\nemt_pdb> Reading molecule in sdf format\n");
		break;
	default:
		fprintf(stdout,"emt_pdb>\nemt_pdb> Warning input format %s not supported\n",ext_in);
	}
}

// Erases the segments that are single amino acids (--nma) and re-initialises the molecule.
static void remove_single_residue_segments( Macromolecule *mol )
{
		pdbIter *iter_seg;
		pdbIter *iter_ch;
		pdbIter *iter_prot = new pdbIter( mol, false, true, true, true );

		Segment *seg;
		Molecule *pro;
		Chain *ch;


		for( iter_prot->pos_molecule = 0; !iter_prot->gend_molecule(); iter_prot->next_molecule() )
		{
			pro = (Molecule *) iter_prot->get_molecule();

			iter_ch = new pdbIter( pro );

			for( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() ) {
				ch = iter_ch->get_chain();
				iter_seg = new pdbIter(ch);
				// Backwards, so that erasing one does not shift those still to be checked
				for( iter_seg->pos_segment = iter_seg->num_segment()-1; iter_seg->pos_segment >= 0; iter_seg->pos_segment-- )
				{
					seg = ( Segment * ) iter_seg->get_segment();

					if ((seg->getLimit()==1) )  {



						ch->erase(iter_seg->pos_segment);




					}
				}
				delete iter_seg;
			}   delete iter_ch;
		}
		mol-> init();
		mol->info(stdout);
}

// Selects chain 'chain' of mol.
static Macromolecule *select_chain_of( Macromolecule *mol, char chain )
{
	Chain *ch;
	pdbIter *iter_ch;
	int sel_Ch=-1;
	iter_ch = new pdbIter( mol ); // iters current protein
	// getting chain number
	for( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() ) {
		ch = iter_ch->get_chain();
		if (chain==ch->getName()[0])
			sel_Ch=iter_ch->pos_chain ;
	}
	delete iter_ch;
	if (sel_Ch==-1) {
		printf("emt_pdb> WARNING chain %c not found\n", chain);
	} else
		printf("emt_pdb> Selecting chain %c\n", chain);
	Conditions *conds= new Conditions();
	Condition *cond= new Condition(-1,-1,-1,-1,sel_Ch,sel_Ch,-1,-1,-1,-1);
	conds->add(cond);
	Macromolecule *sel=mol->select(conds);
	delete conds; // also deletes cond; the selection does not keep them
	return sel;
}

// Selects the residues of the range "ini-end" and writes them to cadena.pdb.
static Macromolecule *select_residue_range( Macromolecule *mol, const char *range )
{
	int initres,endres;
	sscanf(range,"%d-%d",&initres,&endres);
	printf("emt_pdb> Selecting residues from %d to %d\n", initres, endres);
	Conditions *conds= new Conditions();
	Condition *cond= new Condition(-1,-1,-1,-1,-1,-1,initres,endres,-1,-1);
	conds->add(cond);
	Macromolecule * mol2=mol->select(conds);
	delete conds;
	mol2->writePDB("cadena.pdb",!in_rnumb,in_name);
	return mol2;
}

// Writes the dihedral angles and the DISICL secondary structure of mol to <input>.ss.
static void write_dihedral_ss( Macromolecule *mol, const char *input )
{
		// dihedral angles....
		float *di;
		int *ss, dangi;
		Residue * res;
		int Nres;
		int simple;

		FILE *f_out=NULL;

		size_t nbase = strlen(input) > 4 ? strlen(input)-4 : 0; // the name without ".pdb"
		if(nbase > PATH_LEN-4) nbase = PATH_LEN-4; // room for ".ss"
		memcpy(base_name, input, nbase);
		base_name[nbase] = '\0';
		memcpy(out_file, base_name, nbase);
		strcpy(out_file + nbase, ".ss");


		if( !(f_out = fopen(out_file,"w")) )
		{
			fprintf(stderr,"Sorry, unable to write output file! Forcing exit!\n");
			exit(2);
		}

		pdbIter * iter1;
		iter1 = new pdbIter( mol, false, false, true, false );
		int num_res = ( int )iter1->num_fragment();

		mol->all_dihedrals( &di);
		// first SS assign
		dihedrals2DISICL( di, &ss, num_res );

		pdbIter  *iter2;
		dangi=0; Nres=0;
		Chain *ch;
		fprintf(f_out, "# AA   resn  CH     PHI      PSI     OMEGA     DISICL  simple    chi1     chi2     chi3      chi4\n");
		for ( iter1->pos_chain = 0; !iter1->gend_chain(); iter1->next_chain() ) // Iter chains to compute sequential distances fine
		{
			ch = (Chain *) iter1->get_chain();
			iter2 = new pdbIter( ch );
			for ( iter2->pos_fragment = 0; !iter2->gend_fragment(); iter2->next_fragment() )
			{
				res = ( Residue * ) iter2->get_fragment();
				simple=DISICL_d2simple[ss[Nres]];  // change DISICL simple SS classes

				fprintf( f_out, "%3s %8d %2s  %8.3f %8.3f %8.3f  %2d %3s %2d %3s  %8.3f %8.3f %8.3f %8.3f\n",
						res->getName(), res->getIdNumber(), ch->getName(),
						di[dangi], di[dangi+1],  di[dangi+2], // (phi,psi,omega)
						ss[Nres], DISICL_d[ss[Nres]],	simple, DISICL_s[simple],
						di[dangi+3], di[dangi+4], di[dangi+5], di[dangi+6]  // (4x Chi)
				);

				dangi+=7;
				Nres++;
			}
			delete iter2;
		}
		delete iter1;

		fclose(f_out);
}

// Keeps only the atoms whose names are in names[0..n-1].
static Macromolecule *select_named_atoms( Macromolecule *mol, const char *names[], int n )
{
	Conditions *conds= new Conditions();
	Condition *cond= new Condition(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1);
	for(int i=0; i<n; i++)
		cond->add(names[i]);
	conds->add(cond);
	Macromolecule *sel=mol->select(conds);
	delete conds;
	return sel;
}

int main(int argc, char *argv[])
{
	//Read parameters
	void parseOptions(int argc, char** argv);


	timer t;
	Tcoor original_center, invert_original_center;
	char *ext_in,   *ext_out;
	init_aminoacids(Rosseta,pdb);
	int type_in=0; int type_out=0;

	parseOptions(argc,argv);

	//Read Macromolecule
	Macromolecule *mol=new Macromolecule("pdb");




	ext_in=strrchr(input_pdb,'.');
	type_in=format_of_extension(ext_in);

	ext_out=strrchr(output_pdb,'.');
	type_out=format_of_extension(ext_out);

	report_input_format(type_in, ext_in);


	if(!mol->readPDB(input_pdb))
	{
		printf("emt_pdb> Error: Cannot open file %s\n",input_pdb);
		delete mol;
		return 0;
	}

	//Delete hydrogens if selected
	if(in_hy)
	{
		fprintf(stdout,"emt_pdb> Removing hydrogens\n");
		mol->deleteHYDS();

	}

	//Delete waters if selected
	if(in_wat)
	{
		fprintf(stdout,"emt_pdb> Removing waters\n");
		mol->delete_waters();
	}

	mol->info(stdout);


	if (in_nma)
		remove_single_residue_segments(mol);


	// select chain
	// Every selection below shares the atoms of the molecule read: keep them all and free
	// their containers at the end, before the molecule that owns the atoms.
	Macromolecule *mol_read=mol;
	std::vector<Macromolecule *> selections;
	auto narrow = [&](Macromolecule *sel) { selections.push_back(sel); mol=sel; };

	if (in_chain!='\0')
		narrow(select_chain_of(mol, in_chain));

	// selecting residues
	if (in_res[0]!='\0')
		narrow(select_residue_range(mol, in_res));

	if (in_dihe) {
		write_dihedral_ss(mol, input_pdb);
		type_out=3;
	}

	//select backbone
	if ((only_back)&&(type_in==0))
	{
		fprintf(stdout,"emt_pdb> Restricted to backbone\n");
		const char *bb_names[]={" C  "," CA "," N  "," O  "," CB "," HA "," H  "};
		narrow(select_named_atoms(mol, bb_names, 7));
	}

	//Select Alfa Carbons
	if ((only_ca)&&(type_in==0))
	{
		fprintf(stdout,"emt_pdb> Restricted to CA atoms\n");
		const char *ca_names[]={" CA "};
		narrow(select_named_atoms(mol, ca_names, 1));
	}


	if ((euler[0]==0)&&(euler[1]==0)&&(euler[2]==0))
		fprintf(stdout,"emt_pdb> No rotation...\n");
	else {


		//Compute center
		mol->geoCenter( original_center );
		invert_original_center[0] = original_center[0] * ( -1.0 );
		invert_original_center[1] = original_center[1] * ( -1.0 );
		invert_original_center[2] = original_center[2] * ( -1.0 );
		fprintf(stdout,"emt_pdb> Center at %f %f %f\n",original_center[0],original_center[1],original_center[2]);

		fprintf(stdout,"emt_pdb> Rotating PDB wait a moment...\n");

		//Movement to the center of coordinates (necessary for rotation)
		mol->moveAll( invert_original_center );

		//Rotation
		euler[0]*=3.1415297/180.0;
		euler[1]*=3.1415297/180.0;
		euler[2]*=3.1415297/180.0;
		printf("emt_pdb> Euler: %f %f %f\n",euler[0],euler[1],euler[2]);

		EulerRot *rot=new EulerRot(euler[0],euler[1],euler[2],euler_convention);
		mol->applyAtoms(rot);
		delete rot;

		//If the movement is relative, return the Macromolecule to its initial position
		if(!in_origin)
			mol->moveAll(original_center);
	}

	if ((offset[0]==0)&&(offset[1]==0)&&(offset[2]==0))
		fprintf(stdout,"emt_pdb> No translation...\n");
	else {
		//Apply movement
		fprintf(stdout,"emt_pdb> Moving PDB.wait a moment...\n");

		mol->moveAll(offset);

	}

	// save a surface for VMD
	if(in_lsms>0)
		mol->lsms(in_lsms, false);

	//write macromolecule


	switch(type_out)
	{
	case 0:
		fprintf(stdout,"emt_pdb> Saving molecule in PDB format\nemt_pdb>\n");
		mol->writePDB(output_pdb,!in_rnumb,in_name);
		break;
	case 1:
		fprintf(stdout,"emt_pdb> Saving molecule in mol2 format\nemt_pdb>\n");
		mol->writeMol2(output_pdb);
		break;
	case 2:
		fprintf(stdout,"emt_pdb> Saving molecule in sdf format\nemt_pdb>\n");
		mol->writeSDF(output_pdb);
		break;
	case 3:
		fprintf(stdout,"emt_pdb> Saving %s file \nemt_pdb>\n",out_file);

	}

	for(Macromolecule *sel : selections)
		delete_selection(sel);
	delete mol_read;
	return 0;
}


void parseOptions(int argc, char** argv)
{

	string temp;
	chacon::CmdLine cmd("pdbtool", "PDB structure manipulation tool", "1.01" );

	try {
		//
		// Define required arguments no labeled
		//
		UnlabeledValueArg<string> pdb_in("pdb_in","pdb input file", true, "default","pdb_in");
		cmd.add( pdb_in );

		UnlabeledValueArg<string> pdb_out("pdb_out","pdb output file", true, "default","pdb_out");
		cmd.add( pdb_out );

		UnlabeledValueArg<float> E1("Euler_1","First Euler Angle", true, 0,"Euler_1");
		cmd.add( E1 );

		UnlabeledValueArg<float> E2("Euler_2","Second Euler Angle", true, 0,"Euler_2");
		cmd.add( E2 );

		UnlabeledValueArg<float> E3("Euler_3","Third Euler Angle", true, 0,"Euler_3");
		cmd.add( E3 );

		UnlabeledValueArg<float> Ox("X_Offset","X offset", true, 0,"X_offset");
		cmd.add( Ox );

		UnlabeledValueArg<float> Oy("Y_Offset","Y offset", true, 0,"Y_offset");
		cmd.add( Oy );

		UnlabeledValueArg<float> Oz("Z_Offset","Z offset", true, 0,"Z_offset");
		cmd.add( Oz );

		SwitchArg recept("r","relative", "rotation from current center of molecule (does not center the molecule)", false);
		cmd.add( recept );
		//
		// Define labeled arguments
		//

		ValueArg<int> Ec("","Ec", "(by default: 0) Convention of the Euler angles (0=x-convention 1=xyz-convention 2=y-convention)",false,0,"int");
		cmd.add( Ec );

		SwitchArg bck("","bck", "delete side chains", true);
		cmd.add( bck );

		SwitchArg ca("c","ca", "only CAs", true);
		cmd.add( ca );

		SwitchArg hy("","hyd", "Erase hydrogens", true);
		cmd.add( hy );

		SwitchArg wat("","wat", "Erase waters", true);
		cmd.add( wat );


		SwitchArg rnumb("","rnumb", "Renumber the residues", true);
		cmd.add( rnumb );

		SwitchArg dihe("","dihedral", "Save dihedral & secondary structure", true);
		cmd.add( dihe );

		SwitchArg name("n","name", "Simplify atoms names", false);
		cmd.add( name );

		SwitchArg nma("","nma", "Remove single aa chains ", false);
		cmd.add( nma );

		ValueArg<char> sel_chain("","selchain", "select chain",false,'\0',"char");
		cmd.add( sel_chain );

		ValueArg<string> range("s","selrange", " Residue range e.g. -r 6-19",false,"","string");
		cmd.add( range );

		ValueArg<float> lsms("","ms", "save a molecular surface",false,0.0," float");
		cmd.add( lsms );



		// Parse the command line.
		cmd.parse(argc,argv);

		if (range.isSet()) {
			strcpy(in_res,((temp=range.getValue()).c_str()));
		} else in_res[0]='\0';

		// selecting chain
		if (sel_chain.isSet())
			in_chain=sel_chain.getValue();
		else in_chain='\0';

		if (nma.isSet()) {
			in_nma=true;
		}
		if (lsms.isSet())
			in_lsms=lsms.getValue();
		else in_lsms=0;

		strcpy(input_pdb,((temp=pdb_in.getValue()).c_str()));
		strcpy(output_pdb,((temp=pdb_out.getValue()).c_str()));

		euler[0]=E1.getValue();
		euler[1]=E2.getValue();
		euler[2]=E3.getValue();

		offset[0]=Ox.getValue();
		offset[1]=Oy.getValue();
		offset[2]=Oz.getValue();

		in_origin=!recept.isSet();

		euler_convention=Ec.getValue();
		if (bck.isSet())
			only_back=true;
		else
			only_back=false;

		if (dihe.isSet())
			in_dihe=true;
		else
			in_dihe=false;


		if (ca.isSet())
		{
			only_ca=true;
			only_back=false;
		}
		else
			only_ca=false;

		if (rnumb.isSet())
			in_rnumb=true;
		else
			in_rnumb=false;

		if (hy.isSet())
			in_hy=true;
		else
			in_hy=false;

		if (wat.isSet())
			in_wat=true;
		else
			in_wat=false;


		if(name.isSet())
		{
			in_name=true;
		}
		else
		{
			in_name=false;
		}

	} catch ( ArgException& e )
	{
		cout << "  Error->" << e.error() << " " << e.argId() << endl;
	}

}
