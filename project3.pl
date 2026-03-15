#!/usr/bin/perl -w
# Caiden Sunlin 
# Professor DeJongh 
# CSCI 245 
# 
# Assignment: KEGG Simulation 

if ( @ARGV <1) {
	die "You must specifiy the name of the file to open\n";
}
elsif (scalar @ARGV >1){
    die "You can only have one command line argument.\n";
}
chomp(my $first_arg = $ARGV[0] );
open (REACTIONS, $first_arg) 
	or die "This file does not exist\n";

    my %substrates2rxns = (); # Maps substrates to a list of ids. 
    my %rxns2products =(); # Maps substreates to products. 

while(my $reaction = <REACTIONS> ){
    $reaction =~ tr/://d; # Filters through ":" and deletes it.
    &main_proccess($reaction,\%substrates2rxns,\%rxns2products);
}

# After all the elements have been aded to the subs and proudcts hashes, 
# it will see how many reaction steps are nessary to find D gluecose. 
&find_d_gluecose(\%substrates2rxns,\%rxns2products);

#This fitlers the reactions and then checks for the bi_dir and single_dir cases. 
sub main_proccess{
    my ($reaction,$substrates2rxns_ref,
    $rxns2produc_ref) = @_;
    my @react_list = split(" ",$reaction);
    my $length = scalar @react_list;

    # Produces a list of substrates
    my ($product_start,$is_proudct) = (3,0); #starts at three to skip three elements (id,key, and the direction).
    my @substrates = ();
    
        for (my $i = 2; $i < $length; $i++){
            my $cur_reactant = $react_list[$i];
            # adds substreates 
            if ($cur_reactant eq "+" || $cur_reactant eq "=>" || $cur_reactant eq "<=>" || $cur_reactant eq "<="){
                if($is_proudct != 1){ # Takes care of case C00031: 00010: C00022 + C00068 <=> C05125 + C05321
                    push(@substrates, $react_list[$i-1]);
                }
            }
            # Done to find where to start to get the products.
            if ( $cur_reactant eq "=>" || $cur_reactant eq "<=>" || $cur_reactant eq "<=" ){
                $is_proudct =1;
            }

            # Gets the start of the index value to itearte to the product. 
            if ($is_proudct == 0){
                $product_start +=1;
            }
        }

    # Produces a list of products 
    my @products = ();
    for (my $i= $product_start; $i < $length; $i++){
        my $cur_reactant = $react_list[$i];
        if ($cur_reactant ne "+"){
            push(@products, $cur_reactant);
        }
    }
    # print "reactions: @react_list\n";
    # print "products: @products\n";
    # print "substrates: @substrates\n";
    
    # Checks which case it should pass it off to. 
    if($reaction =~ /<=>/){
        &forward_dir($react_list[0], $react_list[1], \@substrates,\@products,$substrates2rxns_ref,
        $rxns2produc_ref);
        &backward_dir($react_list[0], $react_list[1], \@substrates,\@products,$substrates2rxns_ref,
        $rxns2produc_ref);
    }
    elsif($reaction =~ /=>/){
        &forward_dir($react_list[0], $react_list[1], \@substrates,\@products,$substrates2rxns_ref,
        $rxns2produc_ref);
    }
    elsif($reaction =~ /<=/){
        &backward_dir($react_list[0], $react_list[1], \@substrates,\@products,$substrates2rxns_ref,
        $rxns2produc_ref);
    }
}

#Case for when a given formula is single directional.
sub forward_dir{
    my ($rid, $mapid, $substrates_ref,$products_ref, $substrates2rxns_ref,
    $rxns2product_ref) = @_;
    # print "reaction is $rid\n";
    # print "map is $mapid\n";
    # print "direction is => \n";

    my $is_mapped =0; # checks for 00010.
    if($mapid eq "00010"){ #checks for 00010 as map.
       $is_mapped =1;
    }

    # This maps substrates to a list of all ids that have it.
    for (my $i = 0; $i < scalar @$substrates_ref; $i++){
        my $substrate = $substrates_ref->[$i];
        # print "substrate is $substrate\n";
        if($is_mapped == 1 && exists $substrates2rxns_ref ->{$substrate}){
            push @{$substrates2rxns_ref -> {$substrate}}, $rid;
        }
        elsif($is_mapped ==1){
            $substrates2rxns_ref ->{$substrate} =[];
            push @{$substrates2rxns_ref -> {$substrate}}, $rid;
        }
    }
    # print "something :@{$substrates2rxns_ref->{'C00031'}}\n";

    #This maps the id(reaction) to a list of all products they produce.
    for (my $i=0; $i<scalar @$products_ref; $i++){
        my $product = $products_ref -> [$i];
        if($is_mapped == 1 && exists $rxns2product_ref -> {$rid}){
            push @{$rxns2product_ref -> {$rid}}, $product;
        }
        elsif($is_mapped ==1){
            $rxns2produc_ref ->{$rid} =[];
            push @{$rxns2product_ref -> {$rid}},$product;
        }
    }
    # print "something :@{$rxns2product_ref->{'C00031'}}\n";
}


# Swaps places with products and substrates. 
sub backward_dir{
    my ($rid, $mapid, $substrates_ref,$products_ref, $substrates2rxns_ref,
    $rxns2product_ref) = @_;
    # print "reaction is $rid\n";
    # print "map is $mapid\n";
    # print "direction is <= \n";

    my $is_mapped =0; # checks for 00010.
    if($mapid eq "00010"){ #checks for 00010 as map.
       $is_mapped =1;
    }

    # This maps substrates to a list of all ids that have it. (products and reactions are swapped.)
    for (my $i = 0; $i < scalar @$products_ref; $i++){
        my $substrate = $products_ref->[$i];
        if($is_mapped == 1 && exists $substrates2rxns_ref ->{$substrate}){
            push @{$substrates2rxns_ref -> {$substrate}}, $rid;
        }
        elsif($is_mapped ==1){
            $substrates2rxns_ref ->{$substrate} =[];
            push @{$substrates2rxns_ref -> {$substrate}}, $rid;
        }
        # print "substrate is $substrate\n";
    }
    # print "something :@{$substrates2rxns_ref->{'C00031'}}\n";
    
    #This maps the id(reaction) to a list of all products they produce. (products and reactions are swapped.)
    for (my $i=0; $i<scalar @$substrates_ref; $i++){
        my $product = $substrates_ref->[$i];
        if($is_mapped == 1 && exists $rxns2product_ref -> {$rid}){
            push @{$rxns2product_ref -> {$rid}}, $product;
        }
        elsif($is_mapped ==1){
            $rxns2produc_ref ->{$rid} =[];
            push @{$rxns2product_ref -> {$rid}},$product;
        }
    }
}

# Takes in the hashes of substrates and products and has a chain reaction 
# until Pyruvate(C00022) is seen 
sub find_d_gluecose{
    my ($substrates2rxns_ref,$rxns2product_ref) = @_;

    my %seen = (); # Hash for all seen reactions.
    my $cur_reactant = "C00031";  # Starts with D-Glucose
    my @cur_reactants = ();                   
    @cur_reactants = @{$substrates2rxns_ref->{$cur_reactant}};                                                                                                                   
    $seen{$cur_reactant} = "seen";
    print "Starting with compound $cur_reactant\n";
    my ($steps,$compound_count) = (0,1); 

    #Iteates until Pyruvate(C00022) is found.
    while($cur_reactant ne "C00022"){

        my @reactions = ();
        my $i=0; 
        # Iteartes through given list of substrates and
        # then checks if their id has seen already, if not it adds them to @reactions.
        while ($i < scalar @cur_reactants ){ 
            $cur_reactant = $cur_reactants[$i];
            if(exists $seen{$cur_reactant}){
            }
            else{
                push(@reactions,$cur_reactant);
                $seen{$cur_reactant} = "seen";
            }
            $i++;
        }


        #Iterates through reactions, then maps said reactions to their products 
        # and then adds there products back to new_cdps if they are not already seen.
        my %new_cpds;
          while($i < scalar @reactions){
            $cur_reactant = $reactions[$i];
             # print "$cur_reactant\n";                                                                                                                
              print "Following reaction $cur_reactant\n";
             my @temp_products = @{$rxns2product_ref->{$cur_reactant}};
           foreach my $product (@temp_products){
                 if(exists $seen{$product}){
                }
                else{
                    print "Reached compound $product\n";
                    $seen{$product} ="seen";
                     $product_key = $product;
                     $compound_count ++;
                     $new_cpds{$product} = 1;
                 }
             }
             $i++;
        }

         @cur_reactants = ();
         foreach my $cpd (keys %new_cpds) {
             push @cur_reactants, @{$substrates2rxns_ref->{$cpd}};
          }
    $steps++;
    print "After $steps steps, I've seen $compound_count compounds.\n\n";
    }
}
