// SPDX-FileCopyrightText: 2026 LIONant
// SPDX-License-Identifier: MIT

// xLION: do the joint springs deliver what xAnimation asks of them inside a chain?
// A horizontal leg (thigh, shin, foot) on a static hip, every joint a spherical spring to the straight pose, tuned as xAnimation's
// SetTrackingTargets tunes the ragdoll: K = gain * M g l (M, l: the outboard mass and its centre's distance from the joint), and
//  - two-body: hertz from K and Ie = 1 / (1 / avg diag I_A + 1 / avg diag I_B), damping ratio sqrt(M l^2 / Ie) (xAnimation today)
//  - spring inertia: b3SphericalJoint_SetSpringInertia( M l^2 ), hertz from K and M l^2, damping ratio 1 (the same k and c, exact on all axes)
// A spring that delivers K holds a joint T / K off its target under a static torque T.

#include "test_macros.h"

#include "box3d/box3d.h"
#include "box3d/math_functions.h"

#include <math.h>

#define LEG_COUNT 3
#define RAD_TO_DEG ( 180.0f / B3_PI )

typedef struct Leg
{
	b3WorldId worldId;
	b3BodyId bodies[LEG_COUNT];
	b3JointId joints[LEG_COUNT];
	float k[LEG_COUNT], chain[LEG_COUNT], load[LEG_COUNT];
} Leg;

static const float s_mass[LEG_COUNT] = { 8.0f, 3.5f, 1.0f };
static const float s_length[LEG_COUNT] = { 0.45f, 0.42f, 0.2f };
static const float s_half[LEG_COUNT] = { 0.07f, 0.05f, 0.04f };

static float AverageInertia( b3BodyId bodyId )
{
	b3Matrix3 i = b3Body_GetMassData( bodyId ).inertia;
	return ( i.cx.x + i.cy.y + i.cz.z ) / 3.0f;
}

static Leg CreateLegOn( float gain, bool springInertia, bool gravity, bool kinematicHip, b3BodyId* hipId )
{
	Leg leg = { 0 };
	b3WorldDef worldDef = b3DefaultWorldDef();
	worldDef.gravity = gravity ? (b3Vec3){ 0.0f, -9.8f, 0.0f } : b3Vec3_zero;
	leg.worldId = b3CreateWorld( &worldDef );

	b3BodyDef groundDef = b3DefaultBodyDef();
	if ( kinematicHip )
	{
		groundDef.type = b3_kinematicBody;
		groundDef.position = (b3Pos){ 0.0f, 1.0f, 0.0f };
	}
	b3BodyId groundId = b3CreateBody( leg.worldId, &groundDef );
	if ( hipId != NULL )
	{
		*hipId = groundId;
	}

	float x = 0.0f;
	for ( int i = 0; i < LEG_COUNT; ++i )
	{
		b3BodyDef bodyDef = b3DefaultBodyDef();
		bodyDef.type = b3_dynamicBody;
		bodyDef.position = (b3Pos){ x + 0.5f * s_length[i], 1.0f, 0.0f };
		leg.bodies[i] = b3CreateBody( leg.worldId, &bodyDef );

		float hx = 0.5f * s_length[i], h = s_half[i];
		b3ShapeDef shapeDef = b3DefaultShapeDef();
		shapeDef.density = s_mass[i] / ( 8.0f * hx * h * h );
		b3BoxHull box = b3MakeBoxHull( hx, h, h );
		b3CreateHullShape( leg.bodies[i], &shapeDef, &box.base );
		x += s_length[i];
	}

	for ( int i = 0; i < LEG_COUNT; ++i )
	{
		float m = 0.0f, mx = 0.0f, xi = 0.0f;
		for ( int j = i; j < LEG_COUNT; ++j )
		{
			m += s_mass[j];
			mx += s_mass[j] * ( xi + 0.5f * s_length[j] );
			xi += s_length[j];
		}
		float l = mx / m, chain = m * l * l;
		float invSum = 1.0f / AverageInertia( leg.bodies[i] ) + ( i > 0 ? 1.0f / AverageInertia( leg.bodies[i - 1] ) : 0.0f );
		float ie = 1.0f / invSum;
		leg.k[i] = gain * m * 9.8f * l;
		leg.chain[i] = chain;
		leg.load[i] = m * 9.8f * l;

		b3SphericalJointDef def = b3DefaultSphericalJointDef();
		def.base.bodyIdA = i == 0 ? groundId : leg.bodies[i - 1];
		def.base.bodyIdB = leg.bodies[i];
		def.base.localFrameA.p = i == 0 ? (b3Vec3){ 0.0f, kinematicHip ? 0.0f : 1.0f, 0.0f } : (b3Vec3){ 0.5f * s_length[i - 1], 0.0f, 0.0f };
		def.base.localFrameB.p = (b3Vec3){ -0.5f * s_length[i], 0.0f, 0.0f };
		def.enableSpring = true;
		float inertia = springInertia ? chain : ie;
		def.hertz = sqrtf( leg.k[i] / inertia ) / ( 2.0f * B3_PI );
		def.dampingRatio = sqrtf( chain / inertia );
		def.targetRotation = b3Quat_identity;
		leg.joints[i] = b3CreateSphericalJoint( leg.worldId, &def );
		if ( springInertia )
		{
			b3SphericalJoint_SetSpringInertia( leg.joints[i], chain );
		}
	}
	return leg;
}

static Leg CreateLeg( float gain, bool springInertia, bool gravity )
{
	return CreateLegOn( gain, springInertia, gravity, false, NULL );
}

static b3Quat JointRotation( const Leg* leg, int i )
{
	b3Quat qA = i == 0 ? b3Quat_identity : b3Body_GetRotation( leg->bodies[i - 1] );
	return b3InvMulQuat( qA, b3Body_GetRotation( leg->bodies[i] ) );
}

// Delivered stiffness / asked, per joint, under gravity (bend) or a torque on the foot about the leg (twist)
static void StaticRatios( bool springInertia, bool twist, float ratio[LEG_COUNT], float* readback )
{
	const float gain = 800.0f, torque = 20.0f;
	Leg leg = CreateLeg( gain, springInertia, twist == false );
	for ( int step = 0; step < 240; ++step )
	{
		if ( twist )
		{
			b3Body_ApplyTorque( leg.bodies[LEG_COUNT - 1], (b3Vec3){ torque, 0.0f, 0.0f }, true );
		}
		b3World_Step( leg.worldId, 1.0f / 60.0f, 16 );
	}
	for ( int i = 0; i < LEG_COUNT; ++i )
	{
		float load = twist ? torque : leg.k[i] / gain; // (M g l)
		float angle = b3GetQuatAngle( JointRotation( &leg, i ) );
		ratio[i] = load / ( leg.k[i] * angle );
	}
	*readback = b3Length( b3SphericalJoint_GetTorques( leg.joints[1] ).spring ) / ( twist ? torque : leg.k[1] / gain );
	b3DestroyWorld( leg.worldId );
}

// Per-axis spring inertia: the leg lies along frame A's x, so x is its twist here; (I / 4, I, I) must give a quarter of K in twist and
// all of it in bend
static int TestSpringInertiaAxes( void )
{
	for ( int twist = 0; twist < 2; ++twist )
	{
		const float gain = 800.0f, torque = 20.0f;
		Leg leg = CreateLeg( gain, true, twist == 0 );
		for ( int i = 0; i < LEG_COUNT; ++i )
		{
			b3SphericalJoint_SetSpringInertiaAxes( leg.joints[i], (b3Vec3){ 0.25f * leg.chain[i], leg.chain[i], leg.chain[i] } );
		}
		for ( int step = 0; step < 240; ++step )
		{
			if ( twist )
			{
				b3Body_ApplyTorque( leg.bodies[LEG_COUNT - 1], (b3Vec3){ torque, 0.0f, 0.0f }, true );
			}
			b3World_Step( leg.worldId, 1.0f / 60.0f, 16 );
		}
		float r[LEG_COUNT];
		for ( int i = 0; i < LEG_COUNT; ++i )
		{
			float load = twist ? torque : leg.k[i] / gain;
			r[i] = load / ( leg.k[i] * b3GetQuatAngle( JointRotation( &leg, i ) ) );
		}
		printf( "    spring inertia axes (I/4 twist, I bend), %s: delivered / asked K hip %.2f knee %.2f ankle %.2f\n", twist ? "twist" : "bend ",
				r[0], r[1], r[2] );
		b3DestroyWorld( leg.worldId );
		for ( int i = 0; i < LEG_COUNT; ++i )
		{
			ENSURE_SMALL( r[i] - ( twist ? 0.25f : 1.0f ), 0.05f );
		}
	}
	return 0;
}

// RMS knee error (deg) following a knee bend of 0.6 sin(2 pi 1.5 t) rad, gravity off
static float TrackingRms( bool springInertia, bool targetVelocity )
{
	const float gain = 100.0f, amplitude = 0.6f, omega = 2.0f * B3_PI * 1.5f, dt = 1.0f / 60.0f;
	Leg leg = CreateLeg( gain, springInertia, false );
	b3Vec3 axisZ = { 0.0f, 0.0f, 1.0f };
	float sum = 0.0f;
	int count = 0;
	for ( int step = 1; step <= 240; ++step )
	{
		float t = step * dt;
		b3SphericalJoint_SetTargetRotation( leg.joints[1], b3MakeQuatFromAxisAngle( axisZ, amplitude * sinf( omega * t ) ) );
		if ( targetVelocity )
		{
			b3SphericalJoint_SetSpringTargetVelocity( leg.joints[1], b3MulSV( amplitude * omega * cosf( omega * t ), axisZ ) );
		}
		b3World_Step( leg.worldId, dt, 16 );
		if ( step > 60 )
		{
			b3Quat q = JointRotation( &leg, 1 );
			float angle = 2.0f * atan2f( q.v.z, q.s ), error = angle - amplitude * sinf( omega * t );
			sum += error * error;
			count += 1;
		}
	}
	b3DestroyWorld( leg.worldId );
	return sqrtf( sum / count ) * RAD_TO_DEG;
}

static int TestSpringDeliveryInChain( void )
{
	for ( int twist = 0; twist < 2; ++twist )
	{
		for ( int mode = 0; mode < 2; ++mode )
		{
			float r[LEG_COUNT], readback;
			StaticRatios( mode == 1, twist == 1, r, &readback );
			printf( "    %s %-14s delivered / asked K: hip %.2f knee %.2f ankle %.2f, knee readback / load %.2f\n", twist ? "twist" : "bend ",
					mode ? "spring inertia" : "two-body (xA)", r[0], r[1], r[2], readback );
			ENSURE_SMALL( readback - 1.0f, 0.02f );
			if ( mode == 1 )
			{
				for ( int i = 0; i < LEG_COUNT; ++i )
				{
					ENSURE_SMALL( r[i] - 1.0f, 0.05f );
				}
			}
		}
	}
	return 0;
}

static int TestSpringTargetVelocity( void )
{
	float rms[2][2];
	for ( int mode = 0; mode < 2; ++mode )
	{
		for ( int v = 0; v < 2; ++v )
		{
			rms[mode][v] = TrackingRms( mode == 1, v == 1 );
		}
		printf( "    knee tracking rms, %-14s target velocity off %.2f deg, on %.2f deg\n", mode ? "spring inertia" : "two-body (xA)",
				rms[mode][0], rms[mode][1] );
		ENSURE( rms[mode][1] < 0.5f * rms[mode][0] );
	}
	return 0;
}

// Gravity compensation: each joint's feed-forward = its outboard gravity torque M g l about z; the springs then hold the leg on target
static int TestSpringFeedForward( void )
{
	for ( int mode = 0; mode < 2; ++mode )
	{
		const float gain = 100.0f;
		Leg leg = CreateLeg( gain, mode == 1, true );
		for ( int i = 0; i < LEG_COUNT; ++i )
		{
			b3SphericalJoint_SetSpringFeedForward( leg.joints[i], (b3Vec3){ 0.0f, 0.0f, leg.k[i] / gain } );
		}
		for ( int step = 0; step < 240; ++step )
		{
			b3World_Step( leg.worldId, 1.0f / 60.0f, 16 );
		}
		float e[LEG_COUNT];
		for ( int i = 0; i < LEG_COUNT; ++i )
		{
			e[i] = b3GetQuatAngle( JointRotation( &leg, i ) ) * RAD_TO_DEG;
		}
		printf( "    gravity feed-forward, %-14s error hip %.3f knee %.3f ankle %.3f deg (without: %.3f)\n", mode ? "spring inertia" : "two-body (xA)",
				e[0], e[1], e[2], RAD_TO_DEG / gain );
		for ( int i = 0; i < LEG_COUNT; ++i )
		{
			ENSURE( e[i] < 0.05f * RAD_TO_DEG / gain );
		}
		b3DestroyWorld( leg.worldId );
	}
	return 0;
}

// Speed-dependent cap: while the knee swings, the spring's torque stays under cap - slope |relative speed|
static int TestSpringTorqueSpeedSlope( void )
{
	const float cap = 40.0f, slope = 8.0f, dt = 1.0f / 60.0f;
	Leg leg = CreateLeg( 100.0f, true, false );
	b3SphericalJoint_SetMaxSpringTorque( leg.joints[1], cap );
	b3SphericalJoint_SetSpringTorqueSpeedSlope( leg.joints[1], slope );
	float worst = 0.0f, peak = 0.0f;
	for ( int step = 1; step <= 120; ++step )
	{
		float sign = ( step / 30 ) % 2 ? 1.0f : -1.0f;
		b3SphericalJoint_SetTargetRotation( leg.joints[1], b3MakeQuatFromAxisAngle( (b3Vec3){ 0.0f, 0.0f, 1.0f }, sign ) );
		b3World_Step( leg.worldId, dt, 16 );
		float speed = b3Length( b3Sub( b3Body_GetAngularVelocity( leg.bodies[1] ), b3Body_GetAngularVelocity( leg.bodies[0] ) ) );
		float torque = b3Length( b3SphericalJoint_GetTorques( leg.joints[1] ).spring );
		worst = b3MaxFloat( worst, torque - b3MaxFloat( 0.0f, cap - slope * speed ) );
		peak = b3MaxFloat( peak, speed );
	}
	printf( "    speed cap: peak speed %.1f rad/s, worst torque over the envelope %.2f N m\n", peak, worst );
	b3DestroyWorld( leg.worldId );
	ENSURE( peak > 2.0f );
	ENSURE( worst < 0.05f * cap );
	return 0;
}

// Speed limit (PhysX performance envelope, speed half): a stiff knee spring snapping 1 rad, back and forth every 0.5 s. Unlimited it turns fast; limited to
// vmax it never drives the knee past vmax and still arrives (no gravity: gravity may add speed, the limit only withdraws the spring's own push);
// the gradient lowers the speed under load.
static float KneeSnap( float maxSpeed, float gradient, float* reached )
{
	const float dt = 1.0f / 60.0f;
	Leg leg = CreateLeg( 400.0f, true, false );
	b3SphericalJoint_SetSpringSpeedLimit( leg.joints[1], maxSpeed, gradient );
	float peak = 0.0f, err = 0.0f;
	b3Quat rest = b3InvMulQuat( b3Body_GetRotation( leg.bodies[0] ), b3Body_GetRotation( leg.bodies[1] ) );
	for ( int step = 1; step <= 120; ++step )
	{
		float sign = ( step / 30 ) % 2 ? 1.0f : -1.0f; // (every 0.5 s: before the bodies fall asleep - a target change does not wake them)
		b3Quat target = b3MakeQuatFromAxisAngle( (b3Vec3){ 0.0f, 0.0f, 1.0f }, 0.5f * sign );
		b3SphericalJoint_SetTargetRotation( leg.joints[1], target );
		b3World_Step( leg.worldId, dt, 16 );
		peak = b3MaxFloat( peak, b3Length( b3Sub( b3Body_GetAngularVelocity( leg.bodies[1] ), b3Body_GetAngularVelocity( leg.bodies[0] ) ) ) );
		if ( step % 30 == 29 )
		{
			b3Quat rel = b3InvMulQuat( b3Body_GetRotation( leg.bodies[0] ), b3Body_GetRotation( leg.bodies[1] ) );
			err = b3MaxFloat( err, b3GetQuatAngle( b3InvMulQuat( b3MulQuat( rest, target ), rel ) ) * RAD_TO_DEG );
		}
	}
	b3DestroyWorld( leg.worldId );
	*reached = err;
	return peak;
}

// The same on a hinge: a box on a revolute joint to the ground (no gravity), the spring snapping 1 rad every 0.5 s
static float HingeSnap( float maxSpeed )
{
	b3WorldDef worldDef = b3DefaultWorldDef();
	worldDef.gravity = (b3Vec3){ 0.0f, 0.0f, 0.0f };
	b3WorldId worldId = b3CreateWorld( &worldDef );
	b3BodyDef groundDef = b3DefaultBodyDef();
	b3BodyId groundId = b3CreateBody( worldId, &groundDef );
	b3BodyDef bodyDef = b3DefaultBodyDef();
	bodyDef.type = b3_dynamicBody;
	bodyDef.position = (b3Pos){ 0.25f, 1.0f, 0.0f };
	b3BodyId bodyId = b3CreateBody( worldId, &bodyDef );
	b3ShapeDef shapeDef = b3DefaultShapeDef();
	b3BoxHull box = b3MakeBoxHull( 0.25f, 0.05f, 0.05f );
	b3CreateHullShape( bodyId, &shapeDef, &box.base );
	b3RevoluteJointDef def = b3DefaultRevoluteJointDef();
	def.base.bodyIdA = groundId;
	def.base.bodyIdB = bodyId;
	def.base.localFrameA.p = (b3Vec3){ 0.0f, 1.0f, 0.0f };
	def.base.localFrameB.p = (b3Vec3){ -0.25f, 0.0f, 0.0f };
	def.enableSpring = true;
	def.hertz = 20.0f;
	def.dampingRatio = 1.0f;
	b3JointId jointId = b3CreateRevoluteJoint( worldId, &def );
	b3RevoluteJoint_SetSpringInertia( jointId, b3Body_GetMassData( bodyId ).inertia.cz.z + b3Body_GetMass( bodyId ) * 0.25f * 0.25f ); // (about the pivot)
	b3RevoluteJoint_SetSpringSpeedLimit( jointId, maxSpeed, 0.0f );
	float peak = 0.0f;
	for ( int step = 1; step <= 120; ++step )
	{
		b3RevoluteJoint_SetTargetAngle( jointId, ( step / 30 ) % 2 ? 0.5f : -0.5f );
		b3World_Step( worldId, 1.0f / 60.0f, 16 );
		peak = b3MaxFloat( peak, b3Length( b3Body_GetAngularVelocity( bodyId ) ) );
	}
	b3DestroyWorld( worldId );
	return peak;
}

static int TestSpringSpeedLimit( void )
{
	float e0, e1, e2;
	float free = KneeSnap( 0.0f, 0.0f, &e0 ), limited = KneeSnap( 4.0f, 0.0f, &e1 ), loaded = KneeSnap( 4.0f, 0.001f, &e2 );
	printf( "    speed limit: knee snap peak %.1f rad/s free, %.2f at vmax 4, %.2f with gradient 0.001; error at the end of each snap %.1f / %.1f / %.1f deg\n",
			free, limited, loaded, e0, e1, e2 );
	ENSURE( free > 8.0f );
	ENSURE( limited < 4.0f * 1.2f ); // (the hip's own spring answers the knee's reaction: the relative spin is not the knee's alone)
	ENSURE( loaded < limited );
	ENSURE( e1 < 3.0f );
	float hingeFree = HingeSnap( 0.0f ), hingeLimited = HingeSnap( 3.0f );
	printf( "    speed limit, hinge: peak %.1f rad/s free, %.2f at vmax 3%c", hingeFree, hingeLimited, 10 );
	ENSURE( hingeFree > 6.0f );
	ENSURE( hingeLimited < 3.0f * 1.2f ); // (the point rows share the change with the lever)
	return 0;
}

// Supported mode: the hip is kinematic and moves like a walking pelvis (1.3 m/s forward, 4 cm bob at 2 Hz, 0.3 rad pitch at 1 Hz), every
// target the straight leg at rest relative to the hip. Inertial loads are small next to K: the joints must stay within a degree.
static int TestKinematicHipFollow( void )
{
	const float dt = 1.0f / 60.0f;
	for ( int mode = 0; mode < 2; ++mode )
	{
		b3BodyId hipId;
		Leg leg = CreateLegOn( 800.0f, mode == 1, true, true, &hipId );
		float worst[LEG_COUNT] = { 0 };
		for ( int step = 1; step <= 240; ++step )
		{
			float t = step * dt;
			b3WorldTransform target;
			target.p = (b3Pos){ 1.3f * t, 1.0f + 0.04f * sinf( 4.0f * B3_PI * t ), 0.0f };
			target.q = b3MakeQuatFromAxisAngle( (b3Vec3){ 0.0f, 0.0f, 1.0f }, 0.3f * sinf( 2.0f * B3_PI * t ) );
			b3Body_SetTargetTransform( hipId, target, dt, true );
			b3World_Step( leg.worldId, dt, 16 );
			for ( int i = 0; step > 30 && i < LEG_COUNT; ++i )
			{
				b3Quat qA = b3Body_GetRotation( i == 0 ? hipId : leg.bodies[i - 1] );
				float e = b3GetQuatAngle( b3InvMulQuat( qA, b3Body_GetRotation( leg.bodies[i] ) ) ) * RAD_TO_DEG;
				worst[i] = b3MaxFloat( worst[i], e );
			}
		}
		printf( "    kinematic walking hip, %-14s worst error hip %.2f knee %.2f ankle %.2f deg\n", mode ? "spring inertia" : "two-body (xA)",
				worst[0], worst[1], worst[2] );
		b3DestroyWorld( leg.worldId );
		for ( int i = 0; i < LEG_COUNT; ++i )
		{
			ENSURE( worst[i] < 1.0f );
		}
	}
	return 0;
}

// A foot landing: a vertical leg (thigh, shin, flat foot) under a kinematic hip that steps down 5 cm onto a floor, the targets the straight
// leg, which puts the sole `gap` over the floor. Does anything hold the foot up once it is down (speculative contacts a few cm out)?
static void LandFoot( float gap, float slope, float* hoverCm, float* kneeDeg, float* pushOutN )
{
	const float dt = 1.0f / 60.0f, gain = 800.0f;
	const float lengths[2] = { 0.45f, 0.42f }, masses[3] = { 8.0f, 3.5f, 1.0f };
	const float footHx = 0.12f, footHy = 0.03f, footHz = 0.05f, footOffsetY = -0.04f;
	// the slope plane goes through the origin, normal n; the straight leg + an ankle turned by the slope puts the sole `gap` over it
	b3Quat slopeQ = b3MakeQuatFromAxisAngle( (b3Vec3){ 0.0f, 0.0f, 1.0f }, slope );
	b3Vec3 n = b3RotateVector( slopeQ, (b3Vec3){ 0.0f, 1.0f, 0.0f } );
	b3Vec3 footFromAnkle = b3RotateVector( slopeQ, (b3Vec3){ 0.05f, footOffsetY, 0.0f } );
	float hipY = ( gap + footHy - n.x * footFromAnkle.x - n.y * ( footFromAnkle.y - lengths[0] - lengths[1] ) ) / n.y;

	b3WorldDef worldDef = b3DefaultWorldDef();
	b3WorldId worldId = b3CreateWorld( &worldDef );
	b3BodyDef floorDef = b3DefaultBodyDef();
	floorDef.position = (b3Pos){ -0.5f * n.x, -0.5f * n.y, 0.0f };
	floorDef.rotation = slopeQ;
	b3BodyId floorId = b3CreateBody( worldId, &floorDef );
	b3ShapeDef floorShape = b3DefaultShapeDef();
	b3BoxHull floorBox = b3MakeBoxHull( 5.0f, 0.5f, 5.0f );
	b3CreateHullShape( floorId, &floorShape, &floorBox.base );

	b3BodyDef hipDef = b3DefaultBodyDef();
	hipDef.type = b3_kinematicBody;
	hipDef.position = (b3Pos){ 0.0f, hipY + 0.05f, 0.0f };
	b3BodyId hipId = b3CreateBody( worldId, &hipDef );

	b3BodyId bodies[3];
	float y = hipY + 0.05f;
	for ( int i = 0; i < 3; ++i )
	{
		b3BodyDef def = b3DefaultBodyDef();
		def.type = b3_dynamicBody;
		def.position = i < 2 ? (b3Pos){ 0.0f, y - 0.5f * lengths[i], 0.0f } : (b3Pos){ 0.05f, y + footOffsetY, 0.0f };
		bodies[i] = b3CreateBody( worldId, &def );
		b3BoxHull box = i < 2 ? b3MakeBoxHull( 0.05f, 0.5f * lengths[i], 0.05f ) : b3MakeBoxHull( footHx, footHy, footHz );
		b3ShapeDef shapeDef = b3DefaultShapeDef();
		shapeDef.density = masses[i] / ( i < 2 ? 8.0f * 0.05f * 0.5f * lengths[i] * 0.05f : 8.0f * footHx * footHy * footHz );
		b3CreateHullShape( bodies[i], &shapeDef, &box.base );
		if ( i < 2 )
		{
			y -= lengths[i];
		}
	}

	b3JointId joints[3];
	for ( int i = 0; i < 3; ++i )
	{
		b3BodyId a = i == 0 ? hipId : bodies[i - 1], b = bodies[i];
		float m = 0.0f;
		for ( int j = i; j < 3; ++j )
		{
			m += masses[j];
		}
		float l = i == 0 ? 0.5f : ( i == 1 ? 0.3f : 0.06f );
		float k = gain * m * 9.8f * l, chain = m * l * l;
		float ie = 1.0f / ( 1.0f / AverageInertia( b ) + ( i > 0 ? 1.0f / AverageInertia( a ) : 0.0f ) );
		b3SphericalJointDef def = b3DefaultSphericalJointDef();
		def.base.bodyIdA = a;
		def.base.bodyIdB = b;
		def.base.localFrameA.p = i == 0 ? b3Vec3_zero : (b3Vec3){ 0.0f, -0.5f * lengths[i - 1], 0.0f };
		def.base.localFrameB.p = i < 2 ? (b3Vec3){ 0.0f, 0.5f * lengths[i], 0.0f } : (b3Vec3){ -0.05f, -footOffsetY, 0.0f };
		def.enableSpring = true;
		def.hertz = sqrtf( k / ie ) / ( 2.0f * B3_PI );
		def.dampingRatio = sqrtf( chain / ie );
		def.targetRotation = i == 2 ? slopeQ : b3Quat_identity;
		joints[i] = b3CreateSphericalJoint( worldId, &def );
	}

	float sumSole = 0.0f;
	int count = 0;
	float worstHover = 0.0f, worstKnee = 0.0f, worstPush = 0.0f;
	for ( int step = 1; step <= 90; ++step )
	{
		float t = step * dt;
		b3WorldTransform target = { { 0.0f, hipY + 0.05f * b3MaxFloat( 0.0f, 1.0f - t / 0.25f ), 0.0f }, b3Quat_identity };
		b3Body_SetTargetTransform( hipId, target, dt, true );
		b3World_Step( worldId, dt, 16 );
		if ( t < 0.4f )
		{
			continue;
		}
		b3Pos c = b3Body_GetPosition( bodies[2] );
		float sole = n.x * (float)c.x + n.y * (float)c.y + n.z * (float)c.z - footHy; // (the sole's centre over the plane)
		sumSole += sole;
		count += 1;
		worstHover = b3MaxFloat( worstHover, sole - b3MaxFloat( gap, 0.0f ) );
		worstKnee = b3MaxFloat( worstKnee, b3GetQuatAngle( b3InvMulQuat( b3Body_GetRotation( bodies[0] ), b3Body_GetRotation( bodies[1] ) ) ) * RAD_TO_DEG );
		b3ContactData data[4];
		int n = b3Body_GetContactData( bodies[2], data, 4 );
		float push = 0.0f;
		for ( int c = 0; c < n; ++c )
		{
			for ( int mi = 0; mi < data[c].manifoldCount; ++mi )
			{
				const b3Manifold* mf = data[c].manifolds + mi;
				for ( int p = 0; p < mf->pointCount; ++p )
				{
					if ( mf->points[p].separation > 0.002f )
					{
						push += mf->points[p].totalNormalImpulse / dt;
					}
				}
			}
		}
		worstPush = b3MaxFloat( worstPush, push );
	}
	*hoverCm = 100.0f * worstHover;
	printf( "      (mean sole over the plane %.2f cm)\n", 100.0f * sumSole / count );
	*kneeDeg = worstKnee;
	*pushOutN = worstPush;
	b3DestroyWorld( worldId );
}

// One actuator per joint: is the spring row (spring inertia + target velocity + cap) as good as the R118 explicit drive and the old
// spring + feed-forward velocity motor? Same k, c and cap; the knee follows 0.6 sin(2 pi 1.5 t), gravity on, worst-case knee error.
static float ActuatorTracking( float gain, int actuator, float capFactor, float amplitude )
{
	const float omega = 2.0f * B3_PI * 1.5f, dt = 1.0f / 60.0f;
	Leg leg = CreateLeg( gain, actuator == 0, true );
	b3Vec3 axisZ = { 0.0f, 0.0f, 1.0f };
	for ( int i = 0; i < LEG_COUNT; ++i )
	{
		float cap = capFactor * leg.load[i], c = 2.0f * sqrtf( leg.k[i] * leg.chain[i] );
		if ( actuator == 0 )
		{
			b3SphericalJoint_SetMaxSpringTorque( leg.joints[i], cap );
		}
		else if ( actuator == 1 )
		{
			b3SphericalJoint_EnableSpring( leg.joints[i], false );
			b3SphericalJoint_SetDriveGains( leg.joints[i], (b3Vec3){ leg.k[i], leg.k[i], leg.k[i] }, (b3Vec3){ c, c, c }, cap );
			b3SphericalJoint_SetDriveTarget( leg.joints[i], b3Quat_identity, b3Vec3_zero );
			b3SphericalJoint_EnableDrive( leg.joints[i], true );
		}
		else
		{
			b3SphericalJoint_SetMaxSpringTorque( leg.joints[i], cap );
			b3SphericalJoint_EnableMotor( leg.joints[i], true );
			b3SphericalJoint_SetMaxMotorTorque( leg.joints[i], leg.k[i] ); // (xAnimation: FF 1 x K)
		}
	}
	float worst = 0.0f;
	for ( int step = 1; step <= 240; ++step )
	{
		float t = step * dt, angle = amplitude * sinf( omega * t );
		b3Quat q = b3MakeQuatFromAxisAngle( axisZ, angle );
		b3Vec3 w = b3MulSV( amplitude * omega * cosf( omega * t ), axisZ );
		if ( actuator == 0 )
		{
			b3SphericalJoint_SetTargetRotation( leg.joints[1], q );
			b3SphericalJoint_SetSpringTargetVelocity( leg.joints[1], w );
		}
		else if ( actuator == 1 )
		{
			b3SphericalJoint_SetDriveTarget( leg.joints[1], q, w );
		}
		else
		{
			b3SphericalJoint_SetTargetRotation( leg.joints[1], q );
			b3SphericalJoint_SetMotorVelocity( leg.joints[1], b3RotateVector( b3Body_GetRotation( leg.bodies[0] ), w ) );
		}
		b3World_Step( leg.worldId, dt, 16 );
		if ( step > 60 )
		{
			b3Quat r = JointRotation( &leg, 1 );
			worst = b3MaxFloat( worst, fabsf( 2.0f * atan2f( r.v.z, r.s ) - angle ) * RAD_TO_DEG );
		}
	}
	b3DestroyWorld( leg.worldId );
	return worst;
}

static int TestOneActuator( void )
{
	for ( int g = 0; g < 3; ++g )
	{
		const float gs[] = { 100.0f, 800.0f, 3200.0f };
		float spring = ActuatorTracking( gs[g], 0, 3.0f, 0.0f ), drive = ActuatorTracking( gs[g], 1, 3.0f, 0.0f );
		printf( "    static hold, cap 3 Mgl gain %4.0f: spring row %.2f deg, R118 drive %.2f deg\n", gs[g], spring, drive );
		ENSURE( spring <= drive );
	}
	// (a 3 Mgl cap cannot follow this swing at all - both actuators fall behind and fold; 10 Mgl can)
	const float gains[] = { 100.0f, 800.0f, 3200.0f }, caps[] = { 10.0f, 1000.0f };
	for ( int c = 0; c < 2; ++c )
	{
		for ( int g = 0; g < 3; ++g )
		{
			float e[3];
			for ( int a = 0; a < 3; ++a )
			{
				e[a] = ActuatorTracking( gains[g], a, caps[c], 0.6f );
			}
			printf( "    cap %4.0f Mgl gain %4.0f knee worst error: spring row %.2f deg, R118 drive %.2f deg, spring + FF motor %.2f deg\n",
					caps[c], gains[g], e[0], e[1], e[2] );
			// (at gain 3200, with the stiffer default joint points since 2026-12-03, the R118 drive follows 0.5 deg closer: 2.05 vs 2.61)
			ENSURE( e[0] < e[2] && ( gains[g] > 1000.0f || e[0] <= e[1] ) );
		}
	}
	return 0;
}

// Blocked stance (research revision fixture): a planted leg under hips commanded `drop` too low (the straight leg's sole would be `drop`
// into the floor). B: the pelvis kinematic (Supported today). C: the pelvis dynamic, pulled to the commanded pose by a motor joint with a
// capped force and torque (a yielding pelvis). Legs: springs to straight, gain 800, optional cap (x M g l). What gives: the floor, the knee
// or the pelvis?
static bool s_stiffConstraints = false; // contacts at 120 Hz (static 240) and joint point constraints at 240 Hz instead of 30 / 60
static float s_stretchCm = 0.0f;		 // the leg joints' summed point separation
static float s_footTiltDeg = 0.0f;
static bool s_slidePelvis = false; // the yielding pelvis as a vertical slide (xLIONCore v3) instead of the capped motor joint
static b3JointId s_slideId;

static void BlockedStance( bool dynamicPelvis, float legCap, float drop, float* soleCm, float* kneeDeg, float* pelvisRiseCm )
{
	b3JointId legJoints[3];
	const float dt = 1.0f / 60.0f, gain = 800.0f;
	const float lengths[2] = { 0.45f, 0.42f }, masses[3] = { 8.0f, 3.5f, 1.0f }, pelvisMass = 10.0f;
	const float footHx = 0.12f, footHy = 0.03f, footHz = 0.05f, footOffsetY = -0.04f;
	float hipY = lengths[0] + lengths[1] - footOffsetY + footHy - drop;

	b3WorldDef worldDef = b3DefaultWorldDef();
	b3WorldId worldId = b3CreateWorld( &worldDef );
	b3BodyDef floorDef = b3DefaultBodyDef();
	floorDef.position = (b3Pos){ 0.0f, -0.5f, 0.0f };
	b3BodyId floorId = b3CreateBody( worldId, &floorDef );
	b3ShapeDef floorShape = b3DefaultShapeDef();
	b3BoxHull floorBox = b3MakeBoxHull( 5.0f, 0.5f, 5.0f );
	b3CreateHullShape( floorId, &floorShape, &floorBox.base );

	// the commanded pelvis: kinematic (B), or the anchor a dynamic pelvis is pulled to (C)
	b3BodyDef anchorDef = b3DefaultBodyDef();
	anchorDef.type = b3_kinematicBody;
	anchorDef.position = (b3Pos){ 0.0f, hipY, 0.0f };
	b3BodyId anchorId = b3CreateBody( worldId, &anchorDef );
	b3BodyId pelvisId = anchorId;
	if ( dynamicPelvis )
	{
		b3BodyDef pelvisDef = b3DefaultBodyDef();
		pelvisDef.type = b3_dynamicBody;
		pelvisDef.position = (b3Pos){ 0.0f, hipY + drop, 0.0f }; // (starts where the straight leg stands)
		pelvisId = b3CreateBody( worldId, &pelvisDef );
		b3ShapeDef shapeDef = b3DefaultShapeDef();
		shapeDef.density = pelvisMass / ( 8.0f * 0.15f * 0.1f * 0.1f );
		shapeDef.enableSensorEvents = false;
		b3BoxHull box = b3MakeBoxHull( 0.15f, 0.1f, 0.1f );
		b3CreateHullShape( pelvisId, &shapeDef, &box.base );

		float weight = ( pelvisMass + masses[0] + masses[1] + masses[2] ) * 9.8f;
		if ( s_slidePelvis )
		{
			// xLIONCore's yielding pelvis v3: a vertical slide (prismatic along world up) under the kinematic anchor; its capped motor servos the
			// height back (speed = -translation / 0.1 s, force <= 1.5 x weight), range -1..+15 cm; turning and sideways held exactly. (An uncapped
			// spring does not yield: the force it needs to rise 5 cm beats the floor's soft contact.)
			b3Quat up = { { 0.0f, 0.0f, 0.70710678f }, 0.70710678f }; // (the slide axis is frame A's x: x -> +y, 90 deg about z)
			b3PrismaticJointDef slide = b3DefaultPrismaticJointDef();
			slide.base.bodyIdA = anchorId;
			slide.base.bodyIdB = pelvisId;
			slide.base.localFrameA.q = up;
			slide.base.localFrameB.q = up;
			slide.enableMotor = true;
			slide.maxMotorForce = 1.5f * weight;
			slide.enableLimit = true;
			slide.lowerTranslation = -0.01f;
			slide.upperTranslation = 0.15f;
			s_slideId = b3CreatePrismaticJoint( worldId, &slide );
		}
		else
		{
		b3MotorJointDef motor = b3DefaultMotorJointDef();
		motor.base.bodyIdA = anchorId;
		motor.base.bodyIdB = pelvisId;
		motor.linearHertz = 5.0f;
		motor.linearDampingRatio = 1.0f;
		motor.maxSpringForce = 1.5f * weight;
		motor.angularHertz = 5.0f;
		motor.angularDampingRatio = 1.0f;
		motor.maxSpringTorque = 300.0f;
		b3CreateMotorJoint( worldId, &motor );
		}
	}

	b3BodyId bodies[3];
	float y = ( dynamicPelvis ? hipY + drop : hipY );
	for ( int i = 0; i < 3; ++i )
	{
		b3BodyDef def = b3DefaultBodyDef();
		def.type = b3_dynamicBody;
		def.position = i < 2 ? (b3Pos){ 0.0f, y - 0.5f * lengths[i], 0.0f } : (b3Pos){ 0.05f, y + footOffsetY, 0.0f };
		bodies[i] = b3CreateBody( worldId, &def );
		b3BoxHull box = i < 2 ? b3MakeBoxHull( 0.05f, 0.5f * lengths[i], 0.05f ) : b3MakeBoxHull( footHx, footHy, footHz );
		b3ShapeDef shapeDef = b3DefaultShapeDef();
		shapeDef.density = masses[i] / ( i < 2 ? 8.0f * 0.05f * 0.5f * lengths[i] * 0.05f : 8.0f * footHx * footHy * footHz );
		b3CreateHullShape( bodies[i], &shapeDef, &box.base );
		if ( i < 2 )
		{
			y -= lengths[i];
		}
	}

	for ( int i = 0; i < 3; ++i )
	{
		b3BodyId a = i == 0 ? pelvisId : bodies[i - 1], b = bodies[i];
		float m = 0.0f;
		for ( int j = i; j < 3; ++j )
		{
			m += masses[j];
		}
		float l = i == 0 ? 0.5f : ( i == 1 ? 0.3f : 0.06f );
		float k = gain * m * 9.8f * l, chain = m * l * l;
		b3SphericalJointDef def = b3DefaultSphericalJointDef();
		def.base.bodyIdA = a;
		def.base.bodyIdB = b;
		def.base.localFrameA.p = i == 0 ? b3Vec3_zero : (b3Vec3){ 0.0f, -0.5f * lengths[i - 1], 0.0f };
		def.base.localFrameB.p = i < 2 ? (b3Vec3){ 0.0f, 0.5f * lengths[i], 0.0f } : (b3Vec3){ -0.05f, -footOffsetY, 0.0f };
		def.enableSpring = true;
		def.hertz = sqrtf( k / chain ) / ( 2.0f * B3_PI );
		def.dampingRatio = 1.0f;
		def.targetRotation = b3Quat_identity;
		b3JointId jointId = b3CreateSphericalJoint( worldId, &def );
		b3SphericalJoint_SetSpringInertia( jointId, chain );
		b3SphericalJoint_SetMaxSpringTorque( jointId, legCap * m * 9.8f * l );
		if ( s_stiffConstraints )
		{
			b3Joint_SetConstraintTuning( jointId, 240.0f, 2.0f );
		}
		legJoints[i] = jointId;
	}
	if ( s_stiffConstraints )
	{
		b3World_SetContactTuning( worldId, 120.0f, 10.0f, 3.0f );
	}

	for ( int step = 0; step < 90; ++step )
	{
		if ( dynamicPelvis && s_slidePelvis )
		{
			b3PrismaticJoint_SetMotorSpeed( s_slideId, -b3PrismaticJoint_GetTranslation( s_slideId ) / 0.1f );
		}
		b3World_Step( worldId, dt, 16 );
	}
	s_stretchCm = 0.0f;
	for ( int i = 0; i < 3; ++i )
	{
		s_stretchCm += 100.0f * b3Joint_GetLinearSeparation( legJoints[i] );
	}
	*soleCm = 100.0f * ( (float)b3Body_GetPosition( bodies[2] ).y - footHy ); // (the sole's centre; a fat AABB reads 2 cm low)
	*kneeDeg = b3GetQuatAngle( b3InvMulQuat( b3Body_GetRotation( bodies[0] ), b3Body_GetRotation( bodies[1] ) ) ) * RAD_TO_DEG;
	s_footTiltDeg = b3GetQuatAngle( b3Body_GetRotation( bodies[2] ) ) * RAD_TO_DEG;
	*pelvisRiseCm = 100.0f * ( (float)b3Body_GetPosition( pelvisId ).y - hipY );
	b3DestroyWorld( worldId );
}

static int TestBlockedStance( void )
{
	const float caps[] = { 0.0f, 3.0f };
	for ( int s = 0; s < 2; ++s )
	{
		s_stiffConstraints = s == 1;
		for ( int p = 0; p < 3; ++p )
		{
			s_slidePelvis = p == 2;
			for ( int c = 0; c < 2; ++c )
			{
				float sole, knee, rise;
				BlockedStance( p >= 1, caps[c], 0.05f, &sole, &knee, &rise );
				printf( "    blocked stance, hips 5 cm low, %s, %s pelvis, legs %s: sole %+.2f cm, foot tilt %.1f deg, knee %.1f deg, pelvis over "
						"command %+.2f cm, joint stretch %.2f cm\n",
						s ? "stiff contacts+joints" : "default tuning", p == 0 ? "kinematic" : ( p == 1 ? "yielding (motor)" : "yielding (slide)" ),
						c ? "capped 3 Mgl" : "uncapped", sole, s_footTiltDeg, knee, rise, s_stretchCm );
				if ( s == 1 && p >= 1 )
				{
					ENSURE( sole > -0.2f && rise > 4.5f && s_stretchCm < 0.2f );
				}
			}
		}
	}
	s_stiffConstraints = false;
	s_slidePelvis = false;
	return 0;
}

static int TestFootLanding( void )
{
	const float gaps[] = { 0.005f, 0.0f, -0.01f, -0.03f };
	for ( int g = 0; g < 8; ++g )
	{
		float hover, knee, push, slope = g < 4 ? 0.0f : 15.0f * B3_PI / 180.0f;
		LandFoot( gaps[g % 4], slope, &hover, &knee, &push );
		printf( "    landing, slope %2.0f, straight-leg sole %+.1f cm:", slope * RAD_TO_DEG, 100.0f * gaps[g % 4] );
		printf( " sole over max(gap,0) worst %.2f cm, knee worst %.2f deg, push from points > 2 mm out %.1f N\n",
				hover, knee, push );
	}
	return 0;
}

// A light foot (1 kg) on a static floor carrying a heavy body welded on top: how far does the foot sink? PhysX's rigid contacts hold
// it at its rest offset; Box3D's soft contacts are a spring against the CONTACT's own mass, so the sink grows with load / foot mass.
// tuning 0: the world's defaults (since 2026-12-03 the sub-step's caps: contacts 1/8, joint points 1/4 of its rate); 1: Box3D's old 30 / 60 Hz
static float FootSinkMm( float load, int subSteps, int tuning )
{
	b3WorldDef worldDef = b3DefaultWorldDef();
	b3WorldId worldId = b3CreateWorld( &worldDef );
	float rate = 60.0f * subSteps;
	MAYBE_UNUSED( rate );
	// (tuning 0: the stiff tuning - FLT_MAX, the sub-step's caps; it was the default 2026-12-03..04, reverted: set here explicitly)
	b3World_SetContactTuning( worldId, tuning == 1 ? 30.0f : FLT_MAX, worldDef.contactDampingRatio, worldDef.contactSpeed );
	b3BodyDef floorDef = b3DefaultBodyDef();
	floorDef.position = (b3Pos){ 0.0f, -0.5f, 0.0f };
	b3BodyId floorId = b3CreateBody( worldId, &floorDef );
	b3ShapeDef shapeDef = b3DefaultShapeDef();
	b3BoxHull floorBox = b3MakeBoxHull( 5.0f, 0.5f, 5.0f );
	b3CreateHullShape( floorId, &shapeDef, &floorBox.base );

	b3BodyDef footDef = b3DefaultBodyDef();
	footDef.type = b3_dynamicBody;
	footDef.position = (b3Pos){ 0.0f, 0.03f, 0.0f };
	b3BodyId footId = b3CreateBody( worldId, &footDef );
	b3ShapeDef footShape = b3DefaultShapeDef();
	footShape.density = 1.0f / ( 8.0f * 0.12f * 0.03f * 0.05f );
	b3BoxHull foot = b3MakeBoxHull( 0.12f, 0.03f, 0.05f );
	b3CreateHullShape( footId, &footShape, &foot.base );

	b3BodyDef bodyDef = b3DefaultBodyDef();
	bodyDef.type = b3_dynamicBody;
	bodyDef.position = (b3Pos){ 0.0f, 0.03f + 0.2f, 0.0f };
	b3BodyId bodyId = b3CreateBody( worldId, &bodyDef );
	b3ShapeDef bodyShape = b3DefaultShapeDef();
	bodyShape.density = load / ( 8.0f * 0.05f * 0.15f * 0.05f );
	bodyShape.enableContactEvents = false;
	b3BoxHull body = b3MakeBoxHull( 0.05f, 0.15f, 0.05f );
	b3CreateHullShape( bodyId, &bodyShape, &body.base );

	b3WeldJointDef weld = b3DefaultWeldJointDef();
	weld.base.bodyIdA = footId;
	weld.base.bodyIdB = bodyId;
	weld.base.localFrameA.p = (b3Vec3){ 0.0f, 0.03f, 0.0f };
	weld.base.localFrameB.p = (b3Vec3){ 0.0f, -0.17f, 0.0f };
	weld.base.collideConnected = false;
	b3JointId weldId = b3CreateWeldJoint( worldId, &weld );
	b3Joint_SetConstraintTuning( weldId, tuning == 1 ? 60.0f : FLT_MAX, 2.0f );

	for ( int step = 0; step < 120; ++step )
	{
		b3World_Step( worldId, 1.0f / 60.0f, subSteps );
	}
	float sink = -1000.0f * ( (float)b3Body_GetPosition( footId ).y - 0.03f );
	b3DestroyWorld( worldId );
	return sink;
}

// The stiffer default contacts must not make a stack jitter: 12 boxes (0.5 m) stacked, 3 s, the top box's drift and the stack's
// largest speed in the last second, old 30 / 60 Hz vs the defaults, at 4, 8 and 16 sub-steps
static void Stack( int subSteps, bool old, float* driftMm, float* maxSpeed )
{
	b3WorldDef worldDef = b3DefaultWorldDef();
	b3WorldId worldId = b3CreateWorld( &worldDef );
	b3World_SetContactTuning( worldId, old ? 30.0f : FLT_MAX, worldDef.contactDampingRatio, worldDef.contactSpeed );     // (the stiff one explicit: no longer the default)
	b3BodyDef floorDef = b3DefaultBodyDef();
	floorDef.position = (b3Pos){ 0.0f, -0.5f, 0.0f };
	b3BodyId floorId = b3CreateBody( worldId, &floorDef );
	b3ShapeDef shapeDef = b3DefaultShapeDef();
	b3BoxHull floorBox = b3MakeBoxHull( 5.0f, 0.5f, 5.0f );
	b3CreateHullShape( floorId, &shapeDef, &floorBox.base );
	b3BodyId boxes[12];
	b3BoxHull cube = b3MakeCubeHull( 0.25f );
	for ( int i = 0; i < 12; ++i )
	{
		b3BodyDef def = b3DefaultBodyDef();
		def.type = b3_dynamicBody;
		def.enableSleep = false;
		def.position = (b3Pos){ 0.0f, 0.25f + 0.5f * i, 0.0f };
		boxes[i] = b3CreateBody( worldId, &def );
		b3CreateHullShape( boxes[i], &shapeDef, &cube.base );
	}
	*maxSpeed = 0.0f;
	for ( int step = 0; step < 180; ++step )
	{
		b3World_Step( worldId, 1.0f / 60.0f, subSteps );
		for ( int i = 0; step >= 120 && i < 12; ++i )
		{
			*maxSpeed = b3MaxFloat( *maxSpeed, b3Length( b3Body_GetLinearVelocity( boxes[i] ) ) );
		}
	}
	b3Pos top = b3Body_GetPosition( boxes[11] );
	*driftMm = 1000.0f * sqrtf( (float)( top.x * top.x + top.z * top.z ) );
	b3DestroyWorld( worldId );
}

static int TestStackStillStill( void )
{
	const int subSteps[] = { 4, 8, 16 };
	for ( int s = 0; s < 3; ++s )
	{
		float d0, v0, d1, v1;
		Stack( subSteps[s], true, &d0, &v0 );
		Stack( subSteps[s], false, &d1, &v1 );
		printf( "    stack of 12, %2d sub-steps: old 30 Hz drift %.2f mm, max speed %.4f m/s | defaults drift %.2f mm, max speed %.4f m/s\n",
				subSteps[s], d0, v0, d1, v1 );
		ENSURE( d1 <= 1.2f * d0 + 0.5f && v1 <= 1.2f * v0 + 0.002f ); // (no worse than the old tuning)
	}
	return 0;
}

static int TestFootSinkUnderLoad( void )
{
	const float loads[] = { 10.0f, 31.0f, 80.0f };
	const int subSteps[] = { 4, 8, 16 };
	for ( int t = 0; t < 2; ++t )
	{
		for ( int s = 0; s < 3; ++s )
		{
			printf( "    foot sink, %s, %2d sub-steps: load 10 kg %.2f mm, 31 kg %.2f mm, 80 kg %.2f mm\n",
					t ? "old 30 / 60 Hz" : "defaults now  ", subSteps[s], FootSinkMm( loads[0], subSteps[s], t ),
					FootSinkMm( loads[1], subSteps[s], t ), FootSinkMm( loads[2], subSteps[s], t ) );
		}
	}
	// at 4 sub-steps the defaults are the old values; at 16 the sink under a 31:1 load is 16x smaller (0.21 vs 3.39 mm)
	ENSURE_SMALL( FootSinkMm( 31.0f, 4, 0 ) - FootSinkMm( 31.0f, 4, 1 ), 1.0e-6f );
	ENSURE( FootSinkMm( 31.0f, 16, 0 ) < 0.5f );
	return 0;
}

// Two-way (Tomas 15:51Z: "the environment should also react realistically based on the character"): a powered leg under a kinematic
// hip kicks a box on the floor (hip swing 0 -> 0.9 rad in 0.25 s, the knee held straight). The box's response must come from the leg's
// real mass and capped muscles: a light box flies, a heavy box barely moves, the push never beats the muscles.
// mode 0: springs capped at 3 M g l; 1: springs uncapped; 2: uncapped + PuppetMaster's pin (every leg body's velocity set to its target's)
static void KickBox( float boxMass, int mode, float* moveCm, float* peakForce )
{
	const float dt = 1.0f / 60.0f, gain = 800.0f, hipY = 0.95f;
	const float lengths[2] = { 0.45f, 0.42f }, masses[3] = { 8.0f, 3.5f, 1.0f };
	b3WorldDef worldDef = b3DefaultWorldDef();
	b3WorldId worldId = b3CreateWorld( &worldDef );
	b3BodyDef floorDef = b3DefaultBodyDef();
	floorDef.position = (b3Pos){ 0.0f, -0.5f, 0.0f };
	b3BodyId floorId = b3CreateBody( worldId, &floorDef );
	b3ShapeDef shapeDef = b3DefaultShapeDef();
	b3BoxHull floorBox = b3MakeBoxHull( 5.0f, 0.5f, 5.0f );
	b3CreateHullShape( floorId, &shapeDef, &floorBox.base );

	b3BodyDef boxDef = b3DefaultBodyDef();
	boxDef.type = b3_dynamicBody;
	boxDef.position = (b3Pos){ 0.42f, 0.15f, 0.0f };
	b3BodyId boxId = b3CreateBody( worldId, &boxDef );
	b3ShapeDef boxShape = b3DefaultShapeDef();
	boxShape.density = boxMass / ( 0.3f * 0.3f * 0.3f );
	b3BoxHull box = b3MakeCubeHull( 0.15f );
	b3CreateHullShape( boxId, &boxShape, &box.base );

	b3BodyDef hipDef = b3DefaultBodyDef();
	hipDef.type = b3_kinematicBody;
	hipDef.position = (b3Pos){ 0.0f, hipY, 0.0f };
	b3BodyId hipId = b3CreateBody( worldId, &hipDef );

	// rest offsets of each body's origin from the hip (the leg straight down; the foot forward of the ankle)
	const b3Vec3 offsets[3] = { { 0.0f, -0.225f, 0.0f }, { 0.0f, -0.66f, 0.0f }, { 0.05f, -0.91f, 0.0f } };
	b3BodyId bodies[3];
	b3JointId joints[3];
	for ( int i = 0; i < 3; ++i )
	{
		b3BodyDef def = b3DefaultBodyDef();
		def.type = b3_dynamicBody;
		def.position = (b3Pos){ offsets[i].x, hipY + offsets[i].y, 0.0f };
		bodies[i] = b3CreateBody( worldId, &def );
		b3BoxHull hull = i < 2 ? b3MakeBoxHull( 0.05f, 0.5f * lengths[i], 0.05f ) : b3MakeBoxHull( 0.12f, 0.03f, 0.05f );
		b3ShapeDef s = b3DefaultShapeDef();
		s.density = masses[i] / ( i < 2 ? 8.0f * 0.05f * 0.5f * lengths[i] * 0.05f : 8.0f * 0.12f * 0.03f * 0.05f );
		b3CreateHullShape( bodies[i], &s, &hull.base );
	}
	for ( int i = 0; i < 3; ++i )
	{
		float m = 0.0f;
		for ( int j = i; j < 3; ++j )
		{
			m += masses[j];
		}
		float l = i == 0 ? 0.5f : ( i == 1 ? 0.3f : 0.06f ), k = gain * m * 9.8f * l, chain = m * l * l;
		b3SphericalJointDef def = b3DefaultSphericalJointDef();
		def.base.bodyIdA = i == 0 ? hipId : bodies[i - 1];
		def.base.bodyIdB = bodies[i];
		def.base.localFrameA.p = i == 0 ? b3Vec3_zero : (b3Vec3){ 0.0f, -0.5f * lengths[i - 1], 0.0f };
		def.base.localFrameB.p = i < 2 ? (b3Vec3){ 0.0f, 0.5f * lengths[i], 0.0f } : (b3Vec3){ -0.05f, 0.04f, 0.0f };
		def.enableSpring = true;
		def.hertz = sqrtf( k / chain ) / ( 2.0f * B3_PI );
		def.dampingRatio = 1.0f;
		joints[i] = b3CreateSphericalJoint( worldId, &def );
		b3SphericalJoint_SetSpringInertia( joints[i], chain );
		if ( mode == 0 )
		{
			b3SphericalJoint_SetMaxSpringTorque( joints[i], 3.0f * m * 9.8f * l );
		}
	}

	*peakForce = 0.0f;
	b3Vec3 axisZ = { 0.0f, 0.0f, 1.0f };
	for ( int step = 1; step <= 60; ++step )
	{
		float t = step * dt, angle = 0.9f * b3MinFloat( 1.0f, t / 0.25f ), speed = t < 0.25f ? 0.9f / 0.25f : 0.0f;
		b3Quat q = b3MakeQuatFromAxisAngle( axisZ, angle );
		b3SphericalJoint_SetTargetRotation( joints[0], q );
		b3SphericalJoint_SetSpringTargetVelocity( joints[0], b3MulSV( speed, axisZ ) );
		if ( mode == 2 )
		{
			// PuppetMaster's pin, weight 1: each body's velocity becomes its target's plus the offset closed in one step, gravity cancelled
			for ( int i = 0; i < 3; ++i )
			{
				b3Vec3 target = b3RotateVector( q, offsets[i] );
				b3Vec3 targetVel = b3Cross( b3MulSV( speed, axisZ ), target );
				b3Pos p = b3Body_GetPosition( bodies[i] );
				b3Vec3 offset = { target.x - (float)p.x, hipY + target.y - (float)p.y, target.z - (float)p.z };
				b3Vec3 v = b3MulAdd( targetVel, 1.0f / dt, offset );
				v.y += 9.8f * dt;
				b3Body_SetLinearVelocity( bodies[i], v );
			}
		}
		b3World_Step( worldId, dt, 16 );
		b3ContactData data[8];
		int n = b3Body_GetContactData( boxId, data, 8 );
		float push = 0.0f;
		for ( int c = 0; c < n; ++c )
		{
			b3BodyId a = b3Shape_GetBody( data[c].shapeIdA ), b = b3Shape_GetBody( data[c].shapeIdB );
			if ( B3_ID_EQUALS( a, floorId ) || B3_ID_EQUALS( b, floorId ) )
			{
				continue;
			}
			for ( int mi = 0; mi < data[c].manifoldCount; ++mi )
			{
				for ( int p = 0; p < data[c].manifolds[mi].pointCount; ++p )
				{
					push += data[c].manifolds[mi].points[p].totalNormalImpulse / dt;
				}
			}
		}
		*peakForce = b3MaxFloat( *peakForce, push );
	}
	b3Pos p = b3Body_GetPosition( boxId );
	*moveCm = 100.0f * ( (float)p.x - 0.42f );
	b3DestroyWorld( worldId );
}

static int TestKickBox( void )
{
	const float boxes[2] = { 2.0f, 200.0f };
	float move[3][2], force[3][2];
	for ( int mode = 0; mode < 3; ++mode )
	{
		for ( int b = 0; b < 2; ++b )
		{
			KickBox( boxes[b], mode, &move[mode][b], &force[mode][b] );
		}
		printf( "    kick, %-28s: 2 kg box moves %6.1f cm (peak push %5.0f N), 200 kg box %6.2f cm (peak push %6.0f N)\n",
				mode == 0 ? "capped muscles (3 M g l)" : ( mode == 1 ? "uncapped springs" : "uncapped + PuppetMaster pin" ), move[mode][0],
				force[mode][0], move[mode][1], force[mode][1] );
	}
	// capped muscles: the light box flies, the heavy one stays; uncapped (and the pin) shove 200 kg metres
	ENSURE( move[0][0] > 50.0f && move[0][1] < 1.0f && move[1][1] > 50.0f );
	return 0;
}

// b3Body_ComputeAABB is the shapes' own bounds (xAnimation's gait ground and balancer read feet from it)
static int TestBodyAABBTight( void )
{
	b3WorldDef worldDef = b3DefaultWorldDef();
	b3WorldId worldId = b3CreateWorld( &worldDef );
	b3BodyDef def = b3DefaultBodyDef();
	def.type = b3_dynamicBody;
	def.position = (b3Pos){ 1.0f, 2.0f, 3.0f };
	b3BodyId bodyId = b3CreateBody( worldId, &def );
	b3ShapeDef shapeDef = b3DefaultShapeDef();
	b3BoxHull box = b3MakeBoxHull( 0.12f, 0.03f, 0.05f );
	b3CreateHullShape( bodyId, &shapeDef, &box.base );
	b3World_Step( worldId, 0.0f, 1 );
	b3AABB aabb = b3Body_ComputeAABB( bodyId );
	ENSURE_SMALL( aabb.lowerBound.y - 1.97f, 1.0e-4f );
	ENSURE_SMALL( aabb.upperBound.x - 1.12f, 1.0e-4f );
	b3DestroyWorld( worldId );
	return 0;
}

// joint mass conditioning (b3WorldDef::jointMassRatio, Unreal Chaos' MinParentMassRatio): a chain of 6 light links (0.2 kg) holding a
// 60 kg weight, swinging, 4 sub-steps - the light links stretch under the heavy load; conditioning should cut the stretch
static float HangingChainStretch( float ratio, int subSteps, float* maxStretchCm )
{
	b3WorldDef worldDef = b3DefaultWorldDef();
	worldDef.jointMassRatio = ratio;
	b3WorldId worldId = b3CreateWorld( &worldDef );
	b3BodyDef groundDef = b3DefaultBodyDef();
	b3BodyId groundId = b3CreateBody( worldId, &groundDef );
	const int n = 6;
	const float link = 0.3f;
	b3BodyId bodies[7];
	b3JointId joints[7];
	for ( int i = 0; i <= n; ++i )
	{
		const bool weight = i == n;
		b3BodyDef def = b3DefaultBodyDef();
		def.type = b3_dynamicBody;
		def.position = (b3Pos){ link * ( i + 0.5f ), 3.0f, 0.0f };     // (horizontal: it swings down, the load peaks at the bottom)
		bodies[i] = b3CreateBody( worldId, &def );
		b3ShapeDef shapeDef = b3DefaultShapeDef();
		b3BoxHull box = weight ? b3MakeBoxHull( 0.2f, 0.2f, 0.2f ) : b3MakeBoxHull( 0.5f * link, 0.02f, 0.02f );
		b3CreateHullShape( bodies[i], &shapeDef, &box.base );
		b3MassData md = b3Body_GetMassData( bodies[i] );
		const float mass = weight ? 60.0f : 0.2f;
		md.inertia = b3MulSM( mass / md.mass, md.inertia );
		md.mass = mass;
		b3Body_SetMassData( bodies[i], md );
		b3SphericalJointDef jd = b3DefaultSphericalJointDef();
		jd.base.bodyIdA = i == 0 ? groundId : bodies[i - 1];
		jd.base.bodyIdB = bodies[i];
		jd.base.localFrameA.p = i == 0 ? (b3Vec3){ 0.0f, 3.0f, 0.0f } : (b3Vec3){ 0.5f * link, 0.0f, 0.0f };
		jd.base.localFrameB.p = (b3Vec3){ weight ? -0.2f : -0.5f * link, 0.0f, 0.0f };
		joints[i] = b3CreateSphericalJoint( worldId, &jd );
	}
	float sum = 0.0f;
	*maxStretchCm = 0.0f;
	for ( int step = 0; step < 180; ++step )
	{
		b3World_Step( worldId, 1.0f / 60.0f, subSteps );
		float st = 0.0f;
		for ( int i = 0; i <= n; ++i )
		{
			st += 100.0f * b3Joint_GetLinearSeparation( joints[i] );
		}
		sum += st;
		*maxStretchCm = b3MaxFloat( *maxStretchCm, st );
	}
	b3DestroyWorld( worldId );
	return sum / 180.0f;
}

static int TestMassConditioning( void )
{
	const int subSteps[] = { 4, 8 };
	for ( int s = 0; s < 2; ++s )
	{
		float max0, max1, max2;
		const float off = HangingChainStretch( 0.0f, subSteps[s], &max0 );
		const float r10 = HangingChainStretch( 10.0f, subSteps[s], &max1 );
		const float r3 = HangingChainStretch( 3.0f, subSteps[s], &max2 );
		printf( "    hanging chain (6 x 0.2 kg + 60 kg), %d sub-steps, summed joint stretch mean / max: off %.2f / %.2f cm, ratio 10 %.2f / %.2f cm, ratio 3 %.2f / %.2f cm\n",
				subSteps[s], off, max0, r10, max1, r3, max2 );
		ENSURE( r10 < 0.2f * off && max1 < 0.2f * max0 );     // (measured: 4 sub-steps 33.9 -> 1.6 cm mean, 112 -> 8.3 cm max)
	}
	return 0;
}

int JointDriveTest( void )
{
	RUN_SUBTEST( TestMassConditioning );
	RUN_SUBTEST( TestBodyAABBTight );
	RUN_SUBTEST( TestKickBox );
	RUN_SUBTEST( TestStackStillStill );
	RUN_SUBTEST( TestFootSinkUnderLoad );
	RUN_SUBTEST( TestSpringInertiaAxes );
	RUN_SUBTEST( TestBlockedStance );
	RUN_SUBTEST( TestOneActuator );
	RUN_SUBTEST( TestFootLanding );
	RUN_SUBTEST( TestKinematicHipFollow );
	RUN_SUBTEST( TestSpringDeliveryInChain );
	RUN_SUBTEST( TestSpringTargetVelocity );
	RUN_SUBTEST( TestSpringFeedForward );
	RUN_SUBTEST( TestSpringTorqueSpeedSlope );
	RUN_SUBTEST( TestSpringSpeedLimit );
	return 0;
}
