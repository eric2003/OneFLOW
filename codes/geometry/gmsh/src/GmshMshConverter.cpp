/*---------------------------------------------------------------------------*\
    OneFLOW - LargeScale Multiphysics Scientific Simulation Environment
    Copyright (C) 2017-2026 He Xin and the OneFLOW contributors.
-------------------------------------------------------------------------------
License
    This file is part of OneFLOW.

    OneFLOW is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OneFLOW is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OneFLOW.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/
#include "GmshMshConverter.h"

#include "ProcessRunner.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <utility>
#include <vector>

namespace ONEFLOW
{
namespace
{
std::string FormatName( GmshMshFormat format )
{
    switch ( format )
    {
    case GmshMshFormat::Msh22: return "msh22";
    case GmshMshFormat::Msh41: return "msh41";
    }
    throw std::invalid_argument( "Unsupported target MSH format" );
}

std::string FormatVersion( GmshMshFormat format )
{
    return format == GmshMshFormat::Msh22 ? "2.2" : "4.1";
}

GmshMshFormat ParseFormat( const std::string& version )
{
    if ( version == "2.2" ) return GmshMshFormat::Msh22;
    if ( version == "4.1" ) return GmshMshFormat::Msh41;
    throw std::runtime_error( "Unsupported source MSH version: " + version );
}

GmshMesh ReadMeshFile( const std::filesystem::path& path )
{
    std::ifstream input( path, std::ios::binary );
    if ( !input )
        throw std::runtime_error( "Cannot open MSH file: " + path.string() );
    const std::string content{
        std::istreambuf_iterator<char>( input ),
        std::istreambuf_iterator<char>()
    };
    return ReadGmshAsciiMesh( content );
}

using PhysicalMembership = std::vector<std::pair<int, std::string>>;

PhysicalMembership MembershipFor(
    const GmshMesh& mesh, const GmshElement& element )
{
    PhysicalMembership result;
    const auto entity = mesh.entityPhysicalTags.find(
        { element.entityDimension, element.entityTag } );
    if ( entity == mesh.entityPhysicalTags.end() ) return result;

    for ( long long physicalTag : entity->second )
    {
        const auto name = mesh.physicalNames.find(
            { element.entityDimension, physicalTag } );
        if ( name != mesh.physicalNames.end() )
            result.emplace_back( element.entityDimension, name->second );
        else
            result.emplace_back( element.entityDimension,
                                 "#" + std::to_string( physicalTag ) );
    }
    std::sort( result.begin(), result.end() );
    return result;
}

std::string DescribeElementCounts( const GmshMesh& mesh )
{
    std::map<int, std::size_t> counts;
    for ( const auto& element : mesh.elements )
        ++counts[element.type];

    std::ostringstream out;
    out << "total=" << mesh.elements.size() << ", by Gmsh type={";
    bool first = true;
    for ( const auto& entry : counts )
    {
        if ( !first ) out << ", ";
        out << entry.first << ":" << entry.second;
        first = false;
    }
    out << "}";
    return out.str();
}

std::string DescribeElementTagDifferences(
    const GmshMesh& source, const GmshMesh& converted )
{
    std::map<long long, int> sourceTags;
    std::map<long long, int> convertedTags;
    for ( const auto& element : source.elements )
        sourceTags.emplace( element.tag, element.type );
    for ( const auto& element : converted.elements )
        convertedTags.emplace( element.tag, element.type );

    std::ostringstream out;
    std::size_t missing = 0;
    std::size_t added = 0;
    std::size_t changedType = 0;
    constexpr std::size_t detailLimit = 8;

    for ( const auto& entry : sourceTags )
    {
        const auto found = convertedTags.find( entry.first );
        if ( found == convertedTags.end() )
        {
            if ( missing < detailLimit )
                out << " missing(tag=" << entry.first << ", type=" << entry.second << ")";
            ++missing;
        }
        else if ( found->second != entry.second )
        {
            if ( changedType < detailLimit )
                out << " type-changed(tag=" << entry.first << ", source="
                    << entry.second << ", converted=" << found->second << ")";
            ++changedType;
        }
    }
    for ( const auto& entry : convertedTags )
    {
        if ( sourceTags.find( entry.first ) == sourceTags.end() )
        {
            if ( added < detailLimit )
                out << " added(tag=" << entry.first << ", type=" << entry.second << ")";
            ++added;
        }
    }

    std::ostringstream summary;
    summary << "tag differences: missing=" << missing
            << ", added=" << added << ", type-changed=" << changedType;
    if ( missing + added + changedType > 0 )
        summary << ";" << out.str();
    if ( missing > detailLimit || added > detailLimit ||
         changedType > detailLimit )
        summary << " (details limited to " << detailLimit << " per category)";
    return summary.str();
}

void ValidateEquivalentMeshes( const GmshMesh& source, const GmshMesh& converted )
{
    if ( source.nodes.size() != converted.nodes.size() )
        throw std::runtime_error(
            "Gmsh conversion changed the node count: source=" +
            std::to_string( source.nodes.size() ) + ", converted=" +
            std::to_string( converted.nodes.size() ) );
    if ( source.elements.size() != converted.elements.size() )
        throw std::runtime_error(
            "Gmsh conversion changed the element count: source{" +
            DescribeElementCounts( source ) + "}, converted{" +
            DescribeElementCounts( converted ) + "}; " +
            DescribeElementTagDifferences( source, converted ) );
    if ( source.physicalNames != converted.physicalNames )
        throw std::runtime_error( "Gmsh conversion changed Physical Names" );

    std::map<long long, const GmshNode*> convertedNodes;
    for ( const auto& node : converted.nodes )
        convertedNodes.emplace( node.tag, &node );
    for ( const auto& node : source.nodes )
    {
        const auto found = convertedNodes.find( node.tag );
        if ( found == convertedNodes.end() )
            throw std::runtime_error( "Gmsh conversion changed node tags" );
        for ( std::size_t axis = 0; axis < 3; ++axis )
        {
            const double a = node.coordinates[axis];
            const double b = found->second->coordinates[axis];
            const double tolerance = 1.0e-12 * std::max( { 1.0, std::abs(a), std::abs(b) } );
            if ( std::abs( a - b ) > tolerance )
                throw std::runtime_error( "Gmsh conversion changed node coordinates" );
        }
    }

    std::map<long long, const GmshElement*> convertedElements;
    for ( const auto& element : converted.elements )
        convertedElements.emplace( element.tag, &element );
    for ( const auto& element : source.elements )
    {
        const auto found = convertedElements.find( element.tag );
        if ( found == convertedElements.end() ||
             found->second->type != element.type ||
             found->second->nodeTags != element.nodeTags )
            throw std::runtime_error(
                "Gmsh conversion changed element tags, types, or connectivity" );
        if ( MembershipFor( source, element ) !=
             MembershipFor( converted, *found->second ) )
            throw std::runtime_error(
                "Gmsh conversion changed Physical Group membership" );
    }
}

class TemporaryOutput
{
public:
    explicit TemporaryOutput( std::filesystem::path path )
        : path_( std::move( path ) ) {}
    ~TemporaryOutput()
    {
        std::error_code ignored;
        std::filesystem::remove( path_, ignored );
    }
    const std::filesystem::path& Path() const { return path_; }
private:
    std::filesystem::path path_;
};
}

GmshMshConversionReport ConvertGmshMshFile(
    const std::string& gmshExecutable,
    const std::filesystem::path& source,
    const std::filesystem::path& destination,
    GmshMshFormat targetFormat )
{
    if ( gmshExecutable.empty() )
        throw std::invalid_argument( "Gmsh executable path must not be empty" );
    if ( source.empty() || destination.empty() )
        throw std::invalid_argument( "MSH source and destination paths are required" );
    if ( !std::filesystem::is_regular_file( source ) )
        throw std::runtime_error( "MSH source file does not exist: " + source.string() );
    if ( std::filesystem::exists( destination ) )
        throw std::runtime_error( "MSH destination already exists: " + destination.string() );

    const auto sourceAbsolute = std::filesystem::absolute( source ).lexically_normal();
    const auto destinationAbsolute =
        std::filesystem::absolute( destination ).lexically_normal();
    if ( sourceAbsolute == destinationAbsolute )
        throw std::invalid_argument( "MSH source and destination must be different files" );

    GmshMesh sourceMesh = ReadMeshFile( source );
    const GmshMshFormat sourceFormat = ParseFormat( sourceMesh.version );
    GmshMshConversionReport report;
    report.sourceFormat = sourceFormat;
    report.targetFormat = targetFormat;
    report.sourceMesh = BuildGmshMeshReadReport( sourceMesh );

    const auto parent = destinationAbsolute.parent_path();
    if ( !parent.empty() ) std::filesystem::create_directories( parent );

    static std::atomic<unsigned long long> sequence{ 0 };
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto suffix = ".oneflow-msh-" + std::to_string( stamp ) + "-" +
                        std::to_string( sequence.fetch_add( 1 ) ) + ".tmp";
    TemporaryOutput temporary( destinationAbsolute.string() + suffix );

    const ProcessResult process = RunProcess(
        gmshExecutable,
        { sourceAbsolute.string(), "-format", FormatName( targetFormat ),
          "-o", temporary.Path().string(), "-save", "-nopopup" } );
    if ( !process.started )
        throw std::runtime_error(
            "Failed to start Gmsh executable '" + gmshExecutable + "': " +
            process.errorMessage );
    if ( process.exitCode != 0 )
        throw std::runtime_error(
            "Gmsh MSH conversion failed with exit code " +
            std::to_string( process.exitCode ) + ": " + process.output );
    if ( !std::filesystem::is_regular_file( temporary.Path() ) )
        throw std::runtime_error( "Gmsh completed without creating the converted MSH file" );

    GmshMesh convertedMesh = ReadMeshFile( temporary.Path() );
    if ( convertedMesh.version != FormatVersion( targetFormat ) )
        throw std::runtime_error(
            "Gmsh produced MSH " + convertedMesh.version +
            " instead of requested MSH " + FormatVersion( targetFormat ) );
    ValidateEquivalentMeshes( sourceMesh, convertedMesh );

    report.convertedMesh = BuildGmshMeshReadReport( convertedMesh );
    report.processOutput = process.output;
    std::filesystem::rename( temporary.Path(), destinationAbsolute );
    return report;
}
}
