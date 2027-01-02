#include <stdio.h>
#include <cli/CmdLine.h>


#include <libpdb/include/Macromolecule.h>
#include <libtools/include/split.h>
#include <libpdb/include/pdbIter.h>
#include <libtools/include/checked_io.h>

#define SWAP(a,b) temp=(a);(a)=(b);(b)=temp;

using namespace TCLAP;
using namespace std;

typedef float Triple[3];

typedef struct {
	int c1;
	char chain_c1;
	int c2;
	char chain_c2;
	float dist;
} constraint;

int num_elem;
char in_input[256],in_xorfiles[256],in_ligand[256];
bool in_old;
char in_receptor[256],in_constr[256],in_output[256], in_cons;

vector<string>  fileNamesXor;

bool in_eval=true;

void parseOptions(int argc, char** argv);

bool check_distance_res(Fragment * res1,Fragment *res2, float min_dist)
{
	bool contA,contA2;
	Atom *a,*a2;
	Tcoor pos_atom1,pos_atom2;
	float dist,min_dist2=min_dist*min_dist;

	contA = true;

	res1->initAll();
	while ( contA != false )
	{
		a = ( Atom * ) res1->getCurrent();
		a->getPosition(pos_atom1);

		res2->initAll();
		contA2=true;
		while( contA2 != false )
		{
			a2 = (Atom*) res2->getCurrent();
			a2->getPosition(pos_atom2);
			dist=(pos_atom2[0]-pos_atom1[0])*(pos_atom2[0]-pos_atom1[0])+
					(pos_atom2[1]-pos_atom1[1])*(pos_atom2[1]-pos_atom1[1])+
					(pos_atom2[2]-pos_atom1[2])*(pos_atom2[2]-pos_atom1[2]);

			if(dist<min_dist2)
				return true;

			contA2=res2->next();
		}
		contA=res1->next();
	}

	return false;
}


// Walk the chains of `mol` for the residue numbered `index` in the chain named
// `chain`, and return it. Reads mol's chain cursor and leaves it where the walk
// stopped; the residue itself is owned by the macromolecule, only the per-chain
// pdbIter is created and released here.
//
// Stops through exit(2) when the residue is not there, which is what both
// callers did. The message names the molecule, so `what` ("ligand" or
// "receptor") is passed in: the two copies of this loop differed in nothing
// else, including the exit code and the printf format.
static Fragment *find_residue(pdbIter *mol, char chain, int index, const char *what)
{
	Fragment *res=NULL;
	bool found=false;
	bool stop=false;
	pdbIter *iter_frag;
	Chain *ch;

	for( mol->pos_chain = 0; !mol->gend_chain() && !stop; mol->next_chain() )
	{
		ch = mol->get_chain();
		if ((ch->getName()[0]==chain)||(index==-1))
		{
			// run residues ch
			iter_frag = new pdbIter(ch);
			for( iter_frag->pos_fragment = 0; !iter_frag->gend_fragment() && !stop; iter_frag->next_fragment() )
			{
				res=iter_frag->get_fragment();

				if (res->getIdNumber() == index)
				{
					found = true; // residue found
					stop = true;
					break; // Break, "res" will retain the correct residue
				}
			}
			delete iter_frag;
		}
	}
	if(!found) // If not found, force exit!
	{
		printf("Msg(check_constrain): %s residue not found! (chain= %c  index= %d)\n",what,chain,index);
		exit(2);
	}
	return res;
}

// True if any residue of `mol` is within `dist` of the `fixed` residue, which
// is the screening the constraint does when one end is "Any". Same chain and
// fragment walk as find_residue, but no exit: not finding one is the normal
// answer here, and it is returned instead.
//
// iterate_first says on which side the walked residue sits in
// check_distance_res(). The two callers passed the pair in opposite orders, so
// the order is carried rather than assumed to be irrelevant.
static bool any_pair_within(pdbIter *mol, char chain, int index, Fragment *fixed, float dist, bool iterate_first)
{
	Fragment *res;
	bool found=false;
	bool stop=false;
	pdbIter *iter_frag;
	Chain *ch;

	for( mol->pos_chain = 0; !mol->gend_chain() && !stop; mol->next_chain() )
	{
		ch = mol->get_chain();
		if ((ch->getName()[0]==chain)||(index==-1))
		{
			// run residues ch
			iter_frag = new pdbIter(ch);
			for( iter_frag->pos_fragment = 0; !iter_frag->gend_fragment() && !stop; iter_frag->next_fragment() )
			{
				res=iter_frag->get_fragment();

				bool near = iterate_first ? check_distance_res(res,fixed,dist)
										  : check_distance_res(fixed,res,dist);
				if(near)
				{
					found=true; // not return here, memory must be deallocated...
					stop=true;
					break;
				}
			}
			delete iter_frag;
		}
	}
	return found;
}


// Return "true" if constrain matched (found)
// fixed?
bool check_constrain(pdbIter *ligand, pdbIter *recpt,  constraint constr) {
	// If both are "Any", then any solution should be OK...
	if(constr.c1 == -1 && constr.c2 == -1)
		return true;

	Fragment *res1=NULL,*res2=NULL;
	bool found=false;

	// Search ligand residue and store it in "res1"
	if(constr.c1 != -1) // If ligand is not "Any"
		res1=find_residue(ligand, constr.chain_c1, constr.c1, "ligand");

	// Search receptor residue and store it in "res2"
	if(constr.c2 != -1) // If receptor is not "Any"
		res2=find_residue(recpt, constr.chain_c2, constr.c2, "receptor");

	// If ligand is NOT "Any" and receptor is NOT "Any" --> direct check between res1 and res2 atoms
	if(constr.c1 != -1 && constr.c2 != -1)
		if(check_distance_res(res1,res2,constr.dist))
		{
			return true;
		}

	// If ligand is "Any" and receptor is NOT "Any" --> Screen ligand residues
	if(constr.c1 == -1 && constr.c2 != -1)
	{
		found=any_pair_within(ligand, constr.chain_c1, constr.c1, res2, constr.dist, true);
	}

	// If receptor is "Any" and ligand is NOT "Any" --> Screen receptor residues
	if(constr.c1 != -1 && constr.c2 == -1)
	{
		found=any_pair_within(recpt, constr.chain_c2, constr.c2, res1, constr.dist, false);
	}

	return found;
}


// Return "true" if constrain matched (found)


int read_constrains(char *name,constraint *buff) {
	char line[100], chain_1, chain_2;
	int cont=0;
	FILE *f;
	char r1[12],r2[12]; // residue indices as text first to avoid bug...
	int c1,c2;
	float dist;
	f=fopen(name,"r");

	chacon::gets_exact(line,99,f, "read_constrains");// Reads the whole file (line by line)
	chacon::gets_exact(line,99,f, "read_constrains");// Reads the whole file (line by line)

	while(!feof(f))
	{
		chacon::scan_exact(fscanf(f,"%*s %c %11s %*s %c %11s %f\n", &chain_1, r1, &chain_2, r2, &dist), 5, "read_constrains");

		if(r1[0] != '-')
			sscanf(r1,"%d",&c1);
		else
			c1 = -1; // "Any"

		if(r2[0] != '-')
			sscanf(r2,"%d",&c2);
		else
			c2 = -1; // "Any"
			
		buff[cont].c1=c2;
		buff[cont].c2=c1;

		if(chain_1 == '-')
			chain_1 = ' ';
		if(chain_2 == '-')
			chain_2 = ' ';
			
		buff[cont].chain_c1 = chain_2;
		buff[cont].chain_c2 = chain_1;
		
		buff[cont].dist = dist;
		
		fprintf(stdout,"fdkcons> INPUT: chain1 \"%c\" residue1 %d  chain2 \"%c\" residue2 %d  distance %f\n", buff[cont].chain_c1, buff[cont].c1, buff[cont].chain_c2, buff[cont].c2, buff[cont].dist);
		cont++;
	}

	fclose(f);
	return cont;
}


int main(int argc, char *argv[])
{
	parseOptions(argc, argv);

	float *buffer;
	bool *valid;
	constraint **buff_cons;
	int num_cons[10];
	int num_xor;
	int npeaksTotal = 0,i,j,cont=0;
	Tcoor original_center,invert_original_center;
	Triple s_rot,s_trans, euler;
	pdbIter * iter_recept,*iter_ligand;
	bool constraints;

	// Initialize aminoacids and nucleotids
	init_aminoacids();

	FILE *f=fopen(in_input,"rb");
	float center[3];

	if (f==NULL) {
		fprintf(stderr, "\n  Error->Cannot open file '%s'\n\n", in_input);
		exit(1);
	}
	chacon::read_exact(&npeaksTotal,  sizeof(int),  1, f, "main");
	fprintf(stdout,"fdkcons>\nfdkcons> npeaksTotal= %d\n",npeaksTotal);
	if (in_old) {chacon::read_exact(&center[0],  sizeof(float),  3, f, "main");
		    fprintf(stderr,"fdkcons> Lig Center: %f %f %f\n", center[0],center[1],center[2]);
	}
	buffer=(float*)malloc(sizeof(float)*num_elem*npeaksTotal);
	valid=(bool*)malloc(sizeof(bool)*npeaksTotal);
	memset(valid,0,npeaksTotal*sizeof(bool));
	chacon::read_exact(buffer,sizeof(float),num_elem*npeaksTotal,f, "main");
	fclose(f);

	num_xor=in_cons;
	if(num_xor < 1) // the parser always sets 1 or more (the main file and the XOR ones)
	{
		fprintf(stderr,"fdkcons> Error, no constraint file\n");
		exit(1);
	}


	buff_cons=(constraint**)malloc(sizeof(constraint*)*num_xor);
	for ( i = 0; i < num_xor ; i++) {
		buff_cons[i]=(constraint*)malloc(sizeof(constraint)*50);
	}

	// read constrains
	fprintf(stdout,"fdkcons> Constraint file %s\n",in_constr);

	num_cons[0]=read_constrains(in_constr,buff_cons[0]);

	// read Xor constrains files...
	for ( i = 1; i < num_xor ; i++) {
		strcpy(in_xorfiles,fileNamesXor[i-1].c_str());
		num_cons[i]=read_constrains(in_xorfiles,buff_cons[i]);
	}

	//
	//

	Macromolecule *ligand=new Macromolecule();
	ligand->readPDB(in_ligand);
	ligand->deleteHYDS();
	ligand->geoCenter( original_center );
	invert_original_center[0] = original_center[0] * ( -1.0 );
	invert_original_center[1] = original_center[1] * ( -1.0 );
	invert_original_center[2] = original_center[2] * ( -1.0 );
	ligand->moveAll( invert_original_center );
	Macromolecule *ligand_ref=new Macromolecule(ligand);
	iter_ligand=new pdbIter(ligand);
	
	fprintf(stderr,"fdkcons>  Ligand center: %f %f %f\n",original_center[0],original_center[1],original_center[2]);

	Macromolecule *recpt=new Macromolecule();
	recpt->readPDB(in_receptor);
	iter_recept=new pdbIter(recpt);


	for ( i = 0; i < npeaksTotal ; i++)
	{
		for(j=0;j<3;j++)
		{
			s_rot[j]=buffer[i*num_elem+j];
			s_trans[j]=buffer[i*num_elem+j+3];
		}

		euler[0]=s_rot[0]*(3.1415297/180.0);
		euler[1]=s_rot[1]*(3.1415297/180.0);
		euler[2]=s_rot[2]*(3.1415297/180.0);
		M4Rot *m4rot =new M4Rot(euler, 0,s_trans);
		ligand->applyAtoms(m4rot,ligand_ref);
		delete m4rot;

		constraints=true;


		for(int xorj=0;xorj<num_xor;xorj++) {

			// if constraint is fulfilled
			constraints=true;
			for(j=0;j<num_cons[xorj] && constraints;j++) // Iter constraints
			{
				if(!check_constrain(iter_ligand,iter_recept, buff_cons[xorj][j]))
				{
					constraints=false;
					break; // If just one constraint is not matched... then exit!
				}
			}

			if(constraints)
			{
				valid[i]=true;
				cont++;
				break;
			}

		}
	}

	fprintf(stdout,"fdkcons> Number of solutions=%d\nfdkcons>\n",cont);
	f=fopen(in_output,"wb");
	fwrite(&cont,sizeof(int),1,f);
	if (in_old) fwrite(&center[0],  sizeof(float),  3, f);
	cont=0;
	for ( i = 0; i < npeaksTotal ; i++)
	{
		if(valid[i])
		{
			fwrite(&(buffer[i*num_elem]),sizeof(float),num_elem,f);
		}
	}
	fclose(f);

	delete iter_ligand;
	delete iter_recept;
	delete ligand;
	delete ligand_ref;
	delete recpt;
	for ( i = 0; i < num_xor ; i++)
		free(buff_cons[i]);
	free(buff_cons);
	free(buffer);
	free(valid);
	return 0;
}



void parseOptions(int argc, char** argv)
{
	string temp;
	chacon::CmdLine cmd("frodockonstraints", "FRODOCK: distance constraints for docking", "3.0" );

	try {
		//
		// Define required arguments no labeled
		//
		UnlabeledValueArg<string> input("input","input file", true, "default","input");
		cmd.add( input );

		UnlabeledValueArg<string> receptor("receptor","receptor pdb file", true, "default","receptor");
		cmd.add( receptor );

		UnlabeledValueArg<string> ligand("ligand","ligand pdb file", true, "default","ligand");
		cmd.add( ligand );

		UnlabeledValueArg<string> constr("constrains","constrains file", true, "default","constrains");
		cmd.add( constr );

		ValueArg < string > output( "o", "output", "output file with the best solutions per cluster", false, "constrains_output.dat", "string" );
		cmd.add( output );

		SwitchArg eval( "e", "evaluated", "file is previously evaluated", false );
		cmd.add( eval );

		ValueArg <string> xorfiles("","xor", "xor extra constrains file\n",false,"constrains file","string");
		cmd.add(xorfiles);

		SwitchArg old( "", "old", "Old format", false );
		cmd.add( old );

		// Parse the command line.
		cmd.parse(argc,argv);

		in_eval=eval.getValue();
		if(in_eval)
		{
			num_elem=11;
		}
		else
		{
			num_elem=7;
		}

		strcpy(in_input,((temp=input.getValue()).c_str()));
		strcpy(in_output,((temp=output.getValue()).c_str()));
		strcpy(in_ligand,((temp=ligand.getValue()).c_str()));
		strcpy(in_receptor,((temp=receptor.getValue()).c_str()));
		strcpy(in_constr,((temp=constr.getValue()).c_str()));
		// reading multiple constrains filer for XOR
		in_cons=1;
		if(xorfiles.isSet()) {
			strcpy(in_xorfiles,((temp=xorfiles.getValue()).c_str()));
			fileNamesXor = split(in_xorfiles, ",");
			in_cons +=fileNamesXor.size();
		}

		  if(old.isSet()) in_old=false;
				        else in_old=true;


	} catch ( ArgException& e )
	{
		cout << "  Error->" << e.error() << " " << e.argId() << endl;
	}

}
